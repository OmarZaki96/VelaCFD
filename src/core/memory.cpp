// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/memory.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include "vela/core/platform.hpp"

#if defined(__linux__)
#include <dirent.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <cerrno>
#include <string>
#endif
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include "vela/core/exec.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/core/platform.hpp"
#if defined(VELA_ENABLE_CUDA)
#include "vela/core/cuda_check.hpp"
#include "vela/core/platform.hpp"
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

#if defined(__linux__)
#include <dlfcn.h>
#include <execinfo.h>
#include <signal.h>
#include <sys/mman.h>
#include <unistd.h>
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

bool hostVisibleArrays = false;
#if defined(VELA_ENABLE_CUDA)
void setHostVisibleArrays() { hostVisibleArrays = true; }
#endif
#if !defined(VELA_ENABLE_CUDA)
// VELA_DEVICE_CHECK: the arrays' pages are readable only while a kernel or a
// copy runs. An access at another time faults; the handler records the call
// stack, opens that array's pages until the next kernel closes them, and the
// run goes on.
bool deviceCheckOn = false;
#if defined(__linux__) && defined(__GLIBC__)
namespace {
constexpr std::size_t kCheckArena = std::size_t(1) << 36;  // address space only
constexpr int kCheckFrames = 24, kCheckSites = 512;
unsigned char* gCheckBase = nullptr;
std::size_t gCheckUsed = 0;
// Never destroyed: arrays with static lifetime are freed at exit.
auto& gCheckBlocks = *new std::map<std::size_t, std::size_t>;     // offset, bytes (whole pages)
auto& gCheckFree = *new std::multimap<std::size_t, std::size_t>;  // bytes, offset
std::mutex gCheckMutex;
std::atomic<int> gCheckDepth{0};
struct CheckSite {
    void* frames[kCheckFrames];
    int n;
    bool kernel;  // a kernel on host memory (else the host on device memory)
};
CheckSite gCheckSites[kCheckSites];
std::atomic<int> gCheckSiteCount{0};
std::atomic_flag gCheckLock = ATOMIC_FLAG_INIT;
struct sigaction gCheckPrev;
// tests/tools/heap_guard.cpp, when preloaded: the region of operator new.
using HeapRegion = void (*)(unsigned char** base, std::size_t* used);
HeapRegion gHeapRegion = nullptr;
std::atomic<bool> gHeapClosed{false};

std::size_t checkPage() {
    static const std::size_t p = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
    return p;
}
void checkProtect(unsigned char* p, std::size_t n, int prot) {
    if (n && mprotect(p, n, prot) != 0) {
        static const char msg[] = "vela: mprotect failed (VELA_DEVICE_CHECK)\n";
        (void)!write(2, msg, sizeof msg - 1);
        std::abort();
    }
}
char gCheckLog[512] = "";  // the log file, if VELA_DEVICE_CHECK_LOG is set
void checkWrite(int fd, const CheckSite& c, int number) {
    dprintf(fd, "VELA_DEVICE_CHECK %d: %s\n", number,
            c.kernel ? "a kernel uses host memory" : "the host uses device memory");
    backtrace_symbols_fd(c.frames, c.n, fd);
}
void checkRecord(bool kernel) {
    CheckSite c{};
    void* f[kCheckFrames + 4];
    const int n = backtrace(f, kCheckFrames + 4);
    // Skip this function, the handler and the signal trampoline.
    for (int i = 3; i < n; ++i) c.frames[c.n++] = f[i];
    c.kernel = kernel;
    while (gCheckLock.test_and_set(std::memory_order_acquire)) {
    }
    const int m = gCheckSiteCount.load();
    bool seen = false;
    for (int s = 0; s < m && !seen; ++s) seen = c.n && gCheckSites[s].n && gCheckSites[s].frames[0] == c.frames[0];
    if (!seen && m < kCheckSites) {
        gCheckSites[m] = c;
        gCheckSiteCount.store(m + 1);
        if (gCheckLog[0]) {
            const int fd = open(gCheckLog, O_WRONLY | O_CREAT | O_APPEND, 0644);
            if (fd >= 0) {
                checkWrite(fd, c, m + 1);
                close(fd);
            }
        }
    }
    gCheckLock.clear(std::memory_order_release);
}
void checkSegv(int sig, siginfo_t* si, void* ctx) {
    auto* a = static_cast<unsigned char*>(si->si_addr);
    const int saved = errno;
    if (a >= gCheckBase && a < gCheckBase + gCheckUsed) {
        // (With a kernel running, another thread opened or closed the pages
        // just now: only open this one.)
        if (gCheckDepth.load() == 0) checkRecord(false);
        auto* page = reinterpret_cast<unsigned char*>(reinterpret_cast<std::uintptr_t>(a) & ~(checkPage() - 1));
        checkProtect(page, checkPage(), PROT_READ | PROT_WRITE);
        errno = saved;
        return;
    }
    if (gHeapRegion) {
        unsigned char* base = nullptr;
        std::size_t used = 0;
        gHeapRegion(&base, &used);
        if (a >= base && a < base + used) {
            if (gHeapClosed.load()) checkRecord(true);
            auto* page = reinterpret_cast<unsigned char*>(reinterpret_cast<std::uintptr_t>(a) & ~(checkPage() - 1));
            checkProtect(page, checkPage(), PROT_READ | PROT_WRITE);
            errno = saved;
            return;
        }
    }
    if (gCheckPrev.sa_flags & SA_SIGINFO) {
        if (gCheckPrev.sa_sigaction) {
            gCheckPrev.sa_sigaction(sig, si, ctx);
            return;
        }
    } else if (gCheckPrev.sa_handler != SIG_DFL && gCheckPrev.sa_handler != SIG_IGN) {
        gCheckPrev.sa_handler(sig);
        return;
    }
    signal(sig, SIG_DFL);
}
// The findings, on stderr at exit (status 86). With VELA_DEVICE_CHECK_LOG=<dir>
// each is in a file there as soon as it happens (checkRecord), and the run's
// own exit status is kept.
void checkReport() {
    const int m = gCheckSiteCount.load();
    if (m == 0 || gCheckLog[0]) return;
    std::fflush(nullptr);
    for (int s = 0; s < m; ++s) checkWrite(2, gCheckSites[s], s + 1);
    _exit(86);
}
void* checkedAllocate(std::size_t bytes) {
    const std::size_t size = (bytes + checkPage() - 1) / checkPage() * checkPage();
    std::lock_guard<std::mutex> g(gCheckMutex);
    std::size_t off;
    if (auto it = gCheckFree.find(size); it != gCheckFree.end()) {
        off = it->second;
        gCheckFree.erase(it);
    } else {
        off = gCheckUsed;
        if (off + size > kCheckArena) throw std::bad_alloc();
        gCheckUsed += size;
    }
    gCheckBlocks[off] = size;
    if (hostVisibleArrays) checkProtect(gCheckBase + off, size, PROT_READ | PROT_WRITE);
    return gCheckBase + off;
}
bool checkedDeallocate(void* p) noexcept {
    auto* a = static_cast<unsigned char*>(p);
    if (a < gCheckBase || a >= gCheckBase + kCheckArena) return false;
    std::lock_guard<std::mutex> g(gCheckMutex);
    const auto it = gCheckBlocks.find(static_cast<std::size_t>(a - gCheckBase));
    if (it == gCheckBlocks.end()) return false;
    gCheckFree.emplace(it->second, it->first);
    gCheckBlocks.erase(it);
    return true;
}
[[maybe_unused]] const bool checkStarted = [] {
    const char* e = std::getenv("VELA_DEVICE_CHECK");
    if (!e || std::atoi(e) != 1) return false;
    void* m = mmap(nullptr, kCheckArena, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (m == MAP_FAILED) {
        std::fprintf(stderr, "VELA_DEVICE_CHECK: no address space\n");
        std::abort();
    }
    madvise(m, kCheckArena, MADV_HUGEPAGE);
    gCheckBase = static_cast<unsigned char*>(m);
    if (const char* dir = std::getenv("VELA_DEVICE_CHECK_LOG"); dir && *dir)
        std::snprintf(gCheckLog, sizeof gCheckLog, "%s/%d.log", dir, static_cast<int>(getpid()));
    void* f[2];
    backtrace(f, 2);  // loads the unwinder now, not in the handler
    gHeapRegion = reinterpret_cast<HeapRegion>(dlsym(RTLD_DEFAULT, "vela_heap_guard_region"));
    struct sigaction sa;
    std::memset(&sa, 0, sizeof sa);
    sa.sa_sigaction = checkSegv;
    sa.sa_flags = SA_SIGINFO | SA_NODEFER;
    sigemptyset(&sa.sa_mask);
    sigaction(SIGSEGV, &sa, &gCheckPrev);
    std::atexit(checkReport);
    deviceCheckOn = true;
    return true;
}();
void heapProtect(int prot) {
    unsigned char* base = nullptr;
    std::size_t used = 0;
    gHeapRegion(&base, &used);
    checkProtect(base, used, prot);
}
}  // namespace
void kernelAccessBegin(bool kernel) {
    if (gCheckDepth.fetch_add(1) == 0 && !hostVisibleArrays)
        checkProtect(gCheckBase, gCheckUsed, PROT_READ | PROT_WRITE);
    if (kernel && gHeapRegion && gCheckDepth.load() == 1) {
        heapProtect(PROT_NONE);
        gHeapClosed.store(true);
    }
}
void kernelAccessEnd(bool) {
    if (gHeapClosed.load() && gCheckDepth.load() == 1) {
        gHeapClosed.store(false);
        heapProtect(PROT_READ | PROT_WRITE);
    }
    if (gCheckDepth.fetch_sub(1) == 1 && !hostVisibleArrays) checkProtect(gCheckBase, gCheckUsed, PROT_NONE);
}
void setHostVisibleArrays() {
    // Only the check for kernels on host memory stays.
    hostVisibleArrays = true;
    if (deviceCheckOn) checkProtect(gCheckBase, gCheckUsed, PROT_READ | PROT_WRITE);
}
#else
void setHostVisibleArrays() { hostVisibleArrays = true; }
void kernelAccessBegin(bool) {}
void kernelAccessEnd(bool) {}
namespace {
void* checkedAllocate(std::size_t) { return nullptr; }
bool checkedDeallocate(void*) noexcept { return false; }
}  // namespace
#endif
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
    const cudaError_t e = hostVisibleArrays ? cudaMallocManaged(&p, bytes)
                          : usePool()       ? cudaMallocAsync(&p, bytes, cudaStreamPerThread)
                                            : cudaMalloc(&p, bytes);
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
    if (!hostVisibleArrays && usePool()) {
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
    // A solver step makes thousands of temporary fields. glibc maps each
    // block above 128 kB fresh from the system and unmaps it on free, so
    // every temporary paid page faults on first touch (10-20% of a step on
    // large meshes). Blocks up to 32 MB now come from the heap, which keeps
    // up to 1 GB of freed memory for reuse. Unchanged when the user sets
    // MALLOC_MMAP_THRESHOLD_ / MALLOC_TRIM_THRESHOLD_; VELA_MALLOC_TUNE=0 off.
    static const bool tuned = [] {
#if defined(__GLIBC__)
        const char* e = std::getenv("VELA_MALLOC_TUNE");
        if (e && std::string(e) == "0") return false;
        if (std::getenv("MALLOC_MMAP_THRESHOLD_") || std::getenv("MALLOC_TRIM_THRESHOLD_")) return false;
        mallopt(M_MMAP_THRESHOLD, 32 << 20);
        mallopt(M_TRIM_THRESHOLD, 1 << 30);
        return true;
#else
        return false;
#endif
    }();
    (void)tuned;
    const bool cached = vela::detail::autoGraphEnabled() && !deviceCheckOn;
    // Debugging aid: VELA_POISON_ALLOC=1 fills new and reused memory with
    // all-ones bytes (NaN as floating point), so reads of unset values show up.
    static const bool poison = std::getenv("VELA_POISON_ALLOC") != nullptr;
    if (cached) {
        auto& list = cpuCache().free[rounded];
        if (!list.empty()) {
            void* p = list.back();
            list.pop_back();
            if (poison) {
                const KernelAccess access(false);
                std::memset(p, 0xff, rounded);
            }
            return p;
        }
    }
    if (deviceCheckOn) {
        void* q = checkedAllocate(bytes);
        if (poison) {
            const KernelAccess access(false);
            std::memset(q, 0xff, bytes);
        }
        return q;
    }
    void* p = platform::alignedAlloc(256, rounded);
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
    if (deviceCheckOn && checkedDeallocate(ptr)) return;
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
    platform::alignedFree(ptr);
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

// HostScope: the host copies of device arrays, by device address.
thread_local int hostModeDepth = 0;  // per thread (vela ensemble runs cases on threads)
namespace {
// Page-locked buffers for the host copies, kept between scopes by size (the
// same arrays come back every time step; pinned copies run at full PCIe speed).
std::multimap<std::size_t, void*>& pinnedPool() {
    thread_local std::multimap<std::size_t, void*> p;
    return p;
}
struct PinnedBuffer {
    void* p = nullptr;
    std::size_t bytes = 0;
    explicit PinnedBuffer(std::size_t n) : bytes(n) {
        if (n == 0) return;
        auto& pool = pinnedPool();
        auto it = pool.lower_bound(n);
        if (it != pool.end() && it->first <= 2 * n + 4096) {
            p = it->second;
            bytes = it->first;
            pool.erase(it);
        } else {
            p = allocatePinned(n);
        }
    }
    PinnedBuffer(const PinnedBuffer&) = delete;
    PinnedBuffer& operator=(const PinnedBuffer&) = delete;
    PinnedBuffer(PinnedBuffer&& o) noexcept : p(o.p), bytes(o.bytes) { o.p = nullptr; }
    ~PinnedBuffer() {
        if (p) pinnedPool().emplace(bytes, p);
    }
    unsigned char* data() const { return static_cast<unsigned char*>(p); }
};
// Lazy host copies (VELA_HOST_SCOPE_LAZY=1, Linux): a large array's host copy
// starts unmapped (PROT_NONE) and is fetched from the device in blocks on
// first touch (SIGSEGV), read-only; a write to a block makes it writable and
// marks it dirty, and only dirty blocks go back at the end of the scope. Once
// a quarter of an array's blocks were fetched the rest come in one copy. The
// host sees the same bytes as with a full copy, so results are unchanged; a
// move of a few parcels on a large mesh copies a few blocks instead of every
// carrier field.
class LazyRegion;
bool lazyFor(const void* dev, std::size_t bytes);
LazyRegion* acquireLazy(const void* dev, std::size_t bytes);
void releaseLazy(LazyRegion* r, bool writeBack, std::size_t& in, std::size_t& back);
unsigned char* lazyData(LazyRegion* r);
bool lazyHostScope();
constexpr std::size_t kLazyMinBytes = std::size_t(1) << 20;

struct HostMirror {
    std::size_t bytes = 0;
    PinnedBuffer host;
    LazyRegion* lazy = nullptr;
    bool dirty = false;
    HostMirror(const void* dev, std::size_t n)
        : HostMirror(n, dev && n >= kLazyMinBytes && lazyHostScope() && lazyFor(dev, n) ? dev : nullptr) {}
    HostMirror(std::size_t n, const void* lazyDev)
        : bytes(n), host(lazyDev ? 0 : n), lazy(lazyDev ? acquireLazy(lazyDev, n) : nullptr) {}
    HostMirror(const HostMirror&) = delete;
    HostMirror& operator=(const HostMirror&) = delete;
    ~HostMirror() {
        if (lazy) {
            std::size_t i = 0, b = 0;
            releaseLazy(lazy, false, i, b);
        }
    }
    unsigned char* data() const { return lazy ? lazyData(lazy) : host.data(); }
};
std::map<const void*, HostMirror>& hostMirrors() {
    thread_local std::map<const void*, HostMirror> m;
    return m;
}
void rawToHost(void* dst, const void* src, std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    RelaxedCapture relaxed;
    VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
#else
    const KernelAccess access(false);
    std::memcpy(dst, src, bytes);
#endif
}
void rawToBackend(void* dst, const void* src, std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    RelaxedCapture relaxed;
    VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
#else
    const KernelAccess access(false);
    std::memcpy(dst, src, bytes);
#endif
}
// The mirror holding the device address p (and its offset), or null.
HostMirror* mirrorOf(const void* p, std::size_t& offset) {
    auto& m = hostMirrors();
    auto it = m.upper_bound(p);
    if (it == m.begin()) return nullptr;
    --it;
    const auto* base = static_cast<const unsigned char*>(it->first);
    const auto* q = static_cast<const unsigned char*>(p);
    if (q < base || q >= base + it->second.bytes) return nullptr;
    offset = static_cast<std::size_t>(q - base);
    return &it->second;
}

#if defined(__linux__)
constexpr std::size_t kLazyBlock = 64 * 1024;
constexpr int kLazySlots = 1024;
// One lazy host copy. The fault handler finds it by address in gLazy (a
// fixed table, no allocation in the handler).
class LazyRegion {
public:
    std::atomic<unsigned char*> base{nullptr};
    std::size_t mapped = 0;  // whole blocks
    std::size_t bytes = 0;   // the device array's size
    const unsigned char* dev = nullptr;
    std::vector<unsigned char> state;  // per block: 0 absent, 1 fetched (read-only), 2 dirty
    std::size_t fetched = 0;
    bool whole = false;  // the rest was fetched in one copy
};
LazyRegion gLazy[kLazySlots];
std::atomic_flag gLazyLock = ATOMIC_FLAG_INIT;
std::mutex gLazySlotMutex;
struct sigaction gPrevSegv;
// Mapped regions kept between scopes, by size (the same arrays come back).
std::multimap<std::size_t, unsigned char*>& lazyPool() {
    static std::multimap<std::size_t, unsigned char*> p;
    return p;
}
std::mutex& lazyPoolMutex() {
    static std::mutex m;
    return m;
}

struct LazySpin {
    LazySpin() {
        while (gLazyLock.test_and_set(std::memory_order_acquire)) {
        }
    }
    ~LazySpin() { gLazyLock.clear(std::memory_order_release); }
    LazySpin(const LazySpin&) = delete;
    LazySpin& operator=(const LazySpin&) = delete;
};

void lazyProtect(unsigned char* p, std::size_t n, int prot) {
    if (mprotect(p, n, prot) != 0) {
        static const char msg[] = "vela: mprotect failed in a lazy host copy\n";
        (void)!write(2, msg, sizeof msg - 1);
        std::abort();
    }
}
// Blocks [k0, k1) from the device, read-only afterwards.
void lazyFetch(LazyRegion& r, std::size_t k0, std::size_t k1) {
    unsigned char* b = r.base.load(std::memory_order_relaxed);
    const std::size_t o0 = k0 * kLazyBlock, o1 = std::min(k1 * kLazyBlock, r.mapped);
    lazyProtect(b + o0, o1 - o0, PROT_READ | PROT_WRITE);
    const std::size_t e = std::min(o1, r.bytes);
    if (e > o0) rawToHost(b + o0, r.dev + o0, e - o0);
    lazyProtect(b + o0, o1 - o0, PROT_READ);
    for (std::size_t k = k0; k < k1; ++k) r.state[k] = 1;
    r.fetched += k1 - k0;
}
void lazyFetchRest(LazyRegion& r) {
    const std::size_t nb = r.state.size();
    for (std::size_t k = 0; k < nb;) {
        if (r.state[k] != 0) {
            ++k;
            continue;
        }
        std::size_t e = k;
        while (e < nb && r.state[e] == 0) ++e;
        lazyFetch(r, k, e);
        k = e;
    }
    r.whole = true;
}
// A fault at a: fetch its block (read), or make a fetched block writable.
bool lazyTouch(void* a) {
    LazySpin lock;
    const auto* q = static_cast<const unsigned char*>(a);
    for (LazyRegion& r : gLazy) {
        unsigned char* b = r.base.load(std::memory_order_acquire);
        if (!b || q < b || q >= b + r.mapped) continue;
        const std::size_t k = static_cast<std::size_t>(q - b) / kLazyBlock;
        if (r.state[k] == 0) {
            lazyFetch(r, k, k + 1);
            if (!r.whole && 4 * r.fetched >= r.state.size()) lazyFetchRest(r);
        } else if (r.state[k] == 1) {
            lazyProtect(b + k * kLazyBlock, std::min(kLazyBlock, r.mapped - k * kLazyBlock), PROT_READ | PROT_WRITE);
            r.state[k] = 2;
        } else {
            return false;  // writable already: not a lazy fault
        }
        return true;
    }
    return false;
}
void lazySegv(int sig, siginfo_t* si, void* ctx) {
    if (lazyTouch(si->si_addr)) return;
    // Not ours: the previous handler, or the default action.
    if (gPrevSegv.sa_flags & SA_SIGINFO) {
        if (gPrevSegv.sa_sigaction) {
            gPrevSegv.sa_sigaction(sig, si, ctx);
            return;
        }
    } else if (gPrevSegv.sa_handler != SIG_DFL && gPrevSegv.sa_handler != SIG_IGN) {
        gPrevSegv.sa_handler(sig);
        return;
    }
    signal(sig, SIG_DFL);  // the instruction faults again and the process stops
}
void installLazyHandler() {
    static std::once_flag once;
    std::call_once(once, [] {
        struct sigaction sa;
        std::memset(&sa, 0, sizeof sa);
        sa.sa_sigaction = lazySegv;
        sa.sa_flags = SA_SIGINFO | SA_NODEFER;
        sigemptyset(&sa.sa_mask);
        sigaction(SIGSEGV, &sa, &gPrevSegv);
    });
}
bool lazyHostScope() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_HOST_SCOPE_LAZY");
        return e && std::atoi(e) == 1;
    }();
    return on;
}
LazyRegion* acquireLazy(const void* dev, std::size_t bytes) {
    installLazyHandler();
    const std::size_t mapped = (bytes + kLazyBlock - 1) / kLazyBlock * kLazyBlock;
    unsigned char* p = nullptr;
    {
        std::lock_guard<std::mutex> g(lazyPoolMutex());
        auto& pool = lazyPool();
        auto it = pool.find(mapped);
        if (it != pool.end()) {
            p = it->second;
            pool.erase(it);
        }
    }
    if (!p) {
        void* m = mmap(nullptr, mapped, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (m == MAP_FAILED) throw std::bad_alloc();
        p = static_cast<unsigned char*>(m);
    }
    std::lock_guard<std::mutex> g(gLazySlotMutex);
    for (LazyRegion& r : gLazy) {
        if (r.base.load(std::memory_order_relaxed)) continue;
        r.mapped = mapped;
        r.bytes = bytes;
        r.dev = static_cast<const unsigned char*>(dev);
        r.state.assign(mapped / kLazyBlock, 0);
        r.fetched = 0;
        r.whole = false;
        r.base.store(p, std::memory_order_release);
        return &r;
    }
    munmap(p, mapped);
    throw std::runtime_error("more than 1024 lazy host copies in one host scope");
}
// Arrays the last scope read almost whole get full (pinned) copies for the
// next 16 scopes, then lazy ones again (the parcels may have left).
std::unordered_map<const void*, int>& lazyHistory() {
    static std::unordered_map<const void*, int> h;
    return h;
}
std::mutex& lazyHistoryMutex() {
    static std::mutex m;
    return m;
}
bool lazyFor(const void* dev, std::size_t) {
    std::lock_guard<std::mutex> g(lazyHistoryMutex());
    auto it = lazyHistory().find(dev);
    if (it == lazyHistory().end()) return true;
    if (--it->second <= 0) lazyHistory().erase(it);
    return false;
}
unsigned char* lazyData(LazyRegion* r) { return r->base.load(std::memory_order_relaxed); }
void releaseLazy(LazyRegion* r, bool writeBack, std::size_t& in, std::size_t& back) {
    unsigned char* b = r->base.load(std::memory_order_relaxed);
    const std::size_t nb = r->state.size();
    in += std::min(r->fetched * kLazyBlock, r->bytes);
    if (writeBack)
        for (std::size_t k = 0; k < nb;) {
            if (r->state[k] != 2) {
                ++k;
                continue;
            }
            std::size_t e = k;
            while (e < nb && r->state[e] == 2) ++e;
            const std::size_t o0 = k * kLazyBlock, o1 = std::min(e * kLazyBlock, r->bytes);
            if (o1 > o0) {
                rawToBackend(const_cast<unsigned char*>(r->dev) + o0, b + o0, o1 - o0);
                back += o1 - o0;
            }
            k = e;
        }
    if (r->whole) {
        std::lock_guard<std::mutex> g(lazyHistoryMutex());
        lazyHistory()[r->dev] = 16;
    }
    lazyProtect(b, r->mapped, PROT_NONE);
    const std::size_t mapped = r->mapped;
    {
        std::lock_guard<std::mutex> g(gLazySlotMutex);
        LazySpin lock;  // no fault handler sees a half-released slot
        r->base.store(nullptr, std::memory_order_release);
    }
    std::lock_guard<std::mutex> g(lazyPoolMutex());
    lazyPool().emplace(mapped, b);
}
#else
class LazyRegion {};
bool lazyHostScope() { return false; }
bool lazyFor(const void*, std::size_t) { return false; }
LazyRegion* acquireLazy(const void*, std::size_t) { return nullptr; }
unsigned char* lazyData(LazyRegion*) { return nullptr; }
void releaseLazy(LazyRegion*, bool, std::size_t&, std::size_t&) {}
#endif
}  // namespace

}  // namespace vela::mem
namespace vela::detail {
void hostScopeDeviceKernel() {
    throw std::logic_error("a device-only kernel (VELA_LAMBDA) ran inside a mem::HostScope; use VELA_HD_LAMBDA");
}
}  // namespace vela::detail
namespace vela::mem {

bool hostScopeEnabled() {
    static const int env = [] {
        const char* e = std::getenv("VELA_HOST_SCOPE");
        return e && *e ? std::atoi(e) : -1;
    }();
#if defined(VELA_ENABLE_CUDA)
    return env != 0;
#else
    return env == 1;
#endif
}

void hostModeBegin() {
    if (hostModeDepth == 0) vela::detail::flushDeferredLaunches();
    ++hostModeDepth;
}

void hostModeEnd() {
    if (--hostModeDepth > 0) return;
    std::size_t in = 0, back = 0, nBack = 0;
    for (auto& [dev, mr] : hostMirrors()) {
        if (mr.lazy) {  // the fetched blocks came in; the dirty ones go back
            std::size_t b = 0;
            releaseLazy(mr.lazy, true, in, b);
            mr.lazy = nullptr;
            back += b;
            if (b) ++nBack;
            continue;
        }
        in += mr.bytes;
        if (mr.dirty) {
            rawToBackend(const_cast<void*>(dev), mr.data(), mr.bytes);
            back += mr.bytes;
            ++nBack;
        }
    }
    static const int report = [] {
        const char* e = std::getenv("VELA_HOST_SCOPE_REPORT");
        return e ? std::atoi(e) : 0;
    }();
    if (report > 0)
        std::fprintf(stderr, "host scope: %zu arrays (%zu bytes) copied in, %zu (%zu bytes) back\n",
                     hostMirrors().size(), in, nBack, back);
    if (report > 1)  // every copy: size, written back or not
        for (auto& [dev, mr] : hostMirrors())
            std::fprintf(stderr, "  %p %zu%s\n", dev, mr.bytes, mr.dirty ? " back" : "");
    hostMirrors().clear();
}

void* hostView(void* dev, std::size_t bytes, bool write) {
    auto& m = hostMirrors();
    auto it = m.find(dev);
    if (it == m.end() || it->second.bytes < bytes) {
        if (it != m.end()) {
            // A larger view of the same block: keep what was written.
            if (it->second.lazy) {
                std::size_t i = 0, b = 0;
                releaseLazy(it->second.lazy, true, i, b);
                it->second.lazy = nullptr;
            } else if (it->second.dirty) {
                rawToBackend(dev, it->second.data(), it->second.bytes);
            }
            m.erase(it);
        }
        it = m.emplace(std::piecewise_construct, std::forward_as_tuple(dev), std::forward_as_tuple(dev, bytes)).first;
        if (!it->second.lazy) rawToHost(it->second.data(), dev, bytes);
    }
    if (write) it->second.dirty = true;
    return it->second.data();
}

namespace {
thread_local const char* memOwnerTag = nullptr;
struct MemTracker {
    std::mutex m;
    std::unordered_map<void*, std::pair<std::size_t, const char*>> live;
    std::map<std::string, long long> byOwner, atPeak, ownPeak, totalAtOwnPeak;
    long long total = 0, peak = 0, sampledAt = 0;
    std::string peakIn;  // owner of the allocation that made the last sampled peak
    std::size_t deviceUsedAtPeak = 0, deviceUsedMax = 0;
};
MemTracker& memTracker() {
    static MemTracker* t = new MemTracker;  // never destroyed: used until exit
    return *t;
}
std::size_t deviceUsedNow() {
#if defined(VELA_ENABLE_CUDA)
    std::size_t freeB = 0, totalB = 0;
    if (cudaMemGetInfo(&freeB, &totalB) != cudaSuccess) {
        (void)cudaGetLastError();
        return 0;
    }
    return totalB - freeB;
#else
    return 0;
#endif
}
void printMemReport() {
    MemTracker& t = memTracker();
    std::lock_guard<std::mutex> lock(t.m);
    const double MiB = 1024.0 * 1024.0;
    std::fprintf(stderr, "\nMemory report (%s backend allocations): peak %.1f MiB live\n", backendName(),
                 t.peak / MiB);
    std::vector<std::pair<long long, std::string>> rows;
    for (const auto& [k, v] : t.atPeak) rows.emplace_back(v, k);
    std::sort(rows.rbegin(), rows.rend());
    std::fprintf(stderr, "  peak reached while allocating for: %s\n", t.peakIn.c_str());
    std::fprintf(stderr, "  %-28s %10s %16s %16s\n", "owner", "at peak", "own largest", "total then");
    for (const auto& [v, k] : rows)
        std::fprintf(stderr, "  %-28s %10.1f MiB %10.1f MiB %10.1f MiB\n", k.c_str(), v / MiB, t.ownPeak[k] / MiB,
                     t.totalAtOwnPeak[k] / MiB);
    if (t.deviceUsedMax > 0)
        std::fprintf(stderr, "  device memory in use: %.1f MiB at the peak, %.1f MiB most seen\n",
                     t.deviceUsedAtPeak / MiB, t.deviceUsedMax / MiB);
}
}  // namespace

bool memReportEnabled() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_MEM_REPORT");
        const bool b = e && *e && std::string(e) != "0";
        if (b) std::atexit(printMemReport);
        return b;
    }();
    return on;
}

MemOwner::MemOwner(const char* owner) noexcept : previous_(memOwnerTag) { memOwnerTag = owner; }
MemOwner::~MemOwner() { memOwnerTag = previous_; }

void* allocate(std::size_t bytes) {
    if (bytes == 0) return nullptr;
    ++transferCounters().allocations;
    void* p = timed("mem::allocate", [&] { return allocateImpl(bytes); });
    if (memReportEnabled()) {
        MemTracker& t = memTracker();
        std::lock_guard<std::mutex> lock(t.m);
        const char* owner = memOwnerTag ? memOwnerTag : "other";
        t.live[p] = {bytes, owner};
        long long& own = t.byOwner[owner];
        own += static_cast<long long>(bytes);
        long long& op = t.ownPeak[owner];
        t.total += static_cast<long long>(bytes);
        if (own > op) {
            op = own;
            t.totalAtOwnPeak[owner] = t.total;
        }
        if (t.total > t.peak) {
            t.peak = t.total;
            // Owner shares and device use are resampled when the peak has
            // grown by 16 MiB, and at every new peak while it is small.
            if (t.peak - t.sampledAt >= (16ll << 20) || t.atPeak.empty()) {
                t.atPeak = t.byOwner;
                t.sampledAt = t.peak;
                t.peakIn = owner;
                t.deviceUsedAtPeak = deviceUsedNow();
                t.deviceUsedMax = std::max(t.deviceUsedMax, t.deviceUsedAtPeak);
            }
        }
    }
    return p;
}

void deallocate(void* ptr) noexcept {
    if (!ptr) return;
    if (memReportEnabled()) {
        MemTracker& t = memTracker();
        std::lock_guard<std::mutex> lock(t.m);
        auto it = t.live.find(ptr);
        if (it != t.live.end()) {
            t.byOwner[it->second.second] -= static_cast<long long>(it->second.first);
            t.total -= static_cast<long long>(it->second.first);
            t.live.erase(it);
        }
    }
    if (hostModeDepth > 0) hostMirrors().erase(ptr);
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
    if (hostModeDepth > 0) {
        std::size_t off = 0;
        if (HostMirror* mr = mirrorOf(dst, off)) {
            std::memcpy(mr->data() + off, src, bytes);
            mr->dirty = true;
            return;
        }
    }
    vela::detail::flushDeferredLaunches();  // queued launches first
    ++transferCounters().hostToDevice;
    transferCounters().hostToDeviceBytes += static_cast<long long>(bytes);
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyHostToDevice", [&] {
        RelaxedCapture relaxed;
        VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
    });
#else
    const KernelAccess access(false);
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToHost(void* dst, const void* src, std::size_t bytes) {
    if (hostModeDepth > 0) {
        std::size_t off = 0;
        if (const HostMirror* mr = mirrorOf(src, off)) {
            std::memcpy(dst, mr->data() + off, bytes);
            return;
        }
    }
    vela::detail::flushDeferredLaunches();  // queued launches first
    ++transferCounters().deviceToHost;
    transferCounters().deviceToHostBytes += static_cast<long long>(bytes);
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyDeviceToHost", [&] {
        RelaxedCapture relaxed;
        VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
    });
#else
    const KernelAccess access(false);
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToBackend(void* dst, const void* src, std::size_t bytes) {
    if (hostModeDepth > 0) {
        std::size_t os = 0, od = 0;
        HostMirror* ms = mirrorOf(src, os);
        HostMirror* md = mirrorOf(dst, od);
        if (ms || md) {
            std::vector<unsigned char> tmp;
            const unsigned char* from = nullptr;
            if (ms) {
                from = ms->data() + os;
            } else {
                tmp.resize(bytes);
                rawToHost(tmp.data(), src, bytes);
                from = tmp.data();
            }
            if (md) {
                std::memmove(md->data() + od, from, bytes);
                md->dirty = true;
            } else {
                rawToBackend(dst, from, bytes);
            }
            return;
        }
    }
    vela::detail::flushDeferredLaunches();  // queued launches first
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyDeviceToDevice", [&] {
        RelaxedCapture relaxed;
        VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToDevice));
    });
    if (hostVisibleArrays && !vela::detail::capturing()) synchronize();
#else
    const KernelAccess access(false);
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

// OpenMP threads spin for a while at every barrier before they sleep.
// When another process already keeps cores busy (a second run on the same
// machine), those spinning threads take turns with the other process's and
// every barrier waits for a time slice: two 4-thread runs on 4 cores were
// 400 times slower than one. So, before main and before any thread starts,
// a run that finds the cores it would use already busy restarts itself once
// with short spinning (GOMP_SPINCOUNT, KMP_BLOCKTIME). An idle machine keeps
// the runtime's own default, so a single run's speed is unchanged, and the
// waiting changes no result. Any wait setting the user made wins, and
// VELA_OMP_WAIT=spin turns the check off.
#if defined(_OPENMP) && defined(__linux__)
namespace {
// Runnable tasks on the machine now (procs_running in /proc/stat).
int runnableTasks() {
    std::FILE* f = std::fopen("/proc/stat", "r");
    if (!f) return -1;
    char line[256];
    int n = -1;
    while (std::fgets(line, sizeof line, f))
        if (std::strncmp(line, "procs_running ", 14) == 0) {
            n = std::atoi(line + 14);
            break;
        }
    std::fclose(f);
    return n;
}

// Threads of other Vela processes on this machine that are still running.
// Each process leaves its thread count in a file named by its pid; files of
// finished processes are removed here. flock orders processes that start
// at the same moment, so the second one sees the first.
int otherVelaThreads(int threads) {
    const char* base = access("/dev/shm", W_OK) == 0 ? "/dev/shm" : "/tmp";
    const std::string dir = std::string(base) + "/vela-omp-" + std::to_string(getuid());
    mkdir(dir.c_str(), 0700);
    const int lock = open((dir + "/lock").c_str(), O_RDWR | O_CREAT, 0600);
    if (lock < 0) return 0;
    flock(lock, LOCK_EX);
    int others = 0;
    if (DIR* d = opendir(dir.c_str())) {
        while (const dirent* e = readdir(d)) {
            const long pid = std::strtol(e->d_name, nullptr, 10);
            if (pid <= 0 || pid == getpid()) continue;
            const std::string f = dir + "/" + e->d_name;
            if (kill(static_cast<pid_t>(pid), 0) != 0 && errno == ESRCH) {
                unlink(f.c_str());
                continue;
            }
            if (std::FILE* in = std::fopen(f.c_str(), "r")) {
                int t = 0;
                if (std::fscanf(in, "%d", &t) == 1) others += std::max(0, t);
                std::fclose(in);
            }
        }
        closedir(d);
    }
    static std::string mine;
    mine = dir + "/" + std::to_string(getpid());
    if (std::FILE* out = std::fopen(mine.c_str(), "w")) {
        std::fprintf(out, "%d\n", threads);
        std::fclose(out);
        // Removed at exit (a crashed run's file goes at the next start).
        std::atexit([] { unlink(mine.c_str()); });
    }
    flock(lock, LOCK_UN);
    close(lock);
    return others;
}

void chooseOmpWait() {
    if (const char* e = std::getenv("VELA_OMP_WAIT"); e && std::strcmp(e, "spin") == 0) return;
    const int threads = omp_get_max_threads();
    const int cores = omp_get_num_procs();
    if (threads <= 1 || cores <= 0) return;
    const int velaOthers = otherVelaThreads(threads);  // also registers this run
    for (const char* v : {"OMP_WAIT_POLICY", "GOMP_SPINCOUNT", "KMP_BLOCKTIME", "KMP_LIBRARY", "VELA_OMP_WAIT_SET"})
        if (const char* e = std::getenv(v); e && *e) return;
    bool busy = threads + velaOthers > cores;
    if (!busy) {
        // Other programs: median of a few snapshots of the runnable tasks,
        // less this process.
        std::vector<int> s;
        for (int i = 0; i < 5; ++i) {
            if (i) {
                struct timespec t {
                    0, 2000000
                };
                nanosleep(&t, nullptr);
            }
            const int n = runnableTasks();
            if (n < 0) return;
            s.push_back(n);
        }
        std::sort(s.begin(), s.end());
        busy = threads + std::max(0, s[2] - 1) > cores;
    }
    if (!busy) return;
    // Restart with the same arguments.
    std::vector<char> cmd;
    if (std::FILE* f = std::fopen("/proc/self/cmdline", "rb")) {
        char buf[4096];
        size_t k;
        while ((k = std::fread(buf, 1, sizeof buf, f)) > 0) cmd.insert(cmd.end(), buf, buf + k);
        std::fclose(f);
    }
    if (cmd.empty()) return;
    if (cmd.back() != '\0') cmd.push_back('\0');
    std::vector<char*> argv;
    for (size_t i = 0; i < cmd.size(); i += std::strlen(&cmd[i]) + 1) argv.push_back(&cmd[i]);
    argv.push_back(nullptr);
    setenv("GOMP_SPINCOUNT", "1000", 1);
    setenv("KMP_BLOCKTIME", "0", 1);
    setenv("VELA_OMP_WAIT_SET", "busy", 1);
    std::fflush(nullptr);
    execv("/proc/self/exe", argv.data());
    // execv failed: carry on with the default waiting.
}

[[maybe_unused]] const bool ompWaitChosen = (chooseOmpWait(), true);
}  // namespace
#endif

void shareHostThreads(int processesOnNode) {
    setHostProcessesOnNode(processesOnNode);
#if defined(_OPENMP)
    if (processesOnNode <= 1 || std::getenv("OMP_NUM_THREADS")) return;
    omp_set_num_threads(std::max(1, omp_get_num_procs() / processesOnNode));
#else
    (void)processesOnNode;
#endif
}

std::string hostThreadsWarning(int processesOnNode) {
#if defined(_OPENMP)
    const int cores = omp_get_num_procs();
    const int threads = omp_get_max_threads();
    if (processesOnNode <= 1 || cores <= 0 || processesOnNode * threads <= cores) return {};
    const char* set = std::getenv("OMP_NUM_THREADS");
    return std::to_string(processesOnNode) + " processes on this machine with " + std::to_string(threads) +
           " OpenMP thread" + (threads == 1 ? "" : "s") + " each" +
           (set && *set ? " (OMP_NUM_THREADS=" + std::string(set) + ")" : std::string()) + " use " +
           std::to_string(processesOnNode * threads) + " threads on " + std::to_string(cores) +
           " cores: the processes wait on each other at every exchange and the run can be many times slower. " +
           (processesOnNode > cores ? "Start at most " + std::to_string(cores) + " processes"
                                    : "Unset OMP_NUM_THREADS, or set it to " +
                                          std::to_string(std::max(1, cores / processesOnNode))) +
           " (the results are the same either way)";
#else
    (void)processesOnNode;
    return {};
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
