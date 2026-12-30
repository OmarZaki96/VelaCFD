// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <cstddef>
#include <cstdlib>
#include <iosfwd>
#include <new>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "vela/core/config.hpp"

namespace vela {

// Raw allocation in the active backend's memory space (device memory for the
// CUDA backend, host memory for the CPU backend). Implemented in
// src/core/memory.cpp, which is the only file that talks to the CUDA runtime
// for memory management.
namespace mem {
void* allocate(std::size_t bytes);
void deallocate(void* ptr) noexcept;
void copyHostToBackend(void* dst, const void* src, std::size_t bytes);
void copyBackendToHost(void* dst, const void* src, std::size_t bytes);
void copyBackendToBackend(void* dst, const void* src, std::size_t bytes);
void synchronize();
// Page-locked host memory (plain host memory on the CPU backend): faster
// host<->device copies, e.g. for staged halo exchanges.
void* allocatePinned(std::size_t bytes);
void deallocatePinned(void* ptr) noexcept;
const char* backendName();
// Makes GPU (localRank % number of GPUs) current for this process, before
// any allocation; decomposed runs start one process per GPU. Returns the
// device index, or -1 on the CPU backend.
int selectDevice(int localRank);
// Total memory of the current GPU in bytes (0 on the CPU backend).
std::size_t deviceMemoryBytes();
// Decomposed runs: splits the host's cores between the processes on this
// node (OpenMP threads = cores / processes), unless OMP_NUM_THREADS is set.
// Oversubscribed OpenMP threads make the processes' halo exchanges wait on
// each other's spinning threads.
void shareHostThreads(int processesOnNode);
// A warning when the processes on this node and their OpenMP threads add up
// to more than its cores (more processes than cores, or OMP_NUM_THREADS set
// too high); empty otherwise. Results do not change, only the speed.
std::string hostThreadsWarning(int processesOnNode);

// Memory report (VELA_MEM_REPORT=1): backend allocations are counted by
// owner, the innermost MemOwner scope of the allocating thread ("other"
// outside any), and at exit the peak of the live total is printed to
// stderr with each owner's share at that moment (and, on the GPU, the
// device memory in use then). Off by default: no cost without the variable.
class MemOwner {
public:
    explicit MemOwner(const char* owner) noexcept;
    ~MemOwner();
    MemOwner(const MemOwner&) = delete;
    MemOwner& operator=(const MemOwner&) = delete;

private:
    const char* previous_;
};
bool memReportEnabled();

// Host<->device copies and allocations since start (for VELA_PROFILE).
struct TransferCounters {
    long long hostToDevice = 0, deviceToHost = 0, allocations = 0;
    long long hostToDeviceBytes = 0, deviceToHostBytes = 0;
};
TransferCounters& transferCounters();
// Sorts the lists of cached free blocks by address. Called at the start
// of each time step or iteration: with the same blocks free at that point,
// the step's allocations then get the same addresses every time, so its
// launch sequences repeat exactly and replay as graphs (autoGraphEnabled()).
void orderFreeBlocks();

// Arrays the host may use directly: for solvers whose own code loops over
// fields on the host (adjointOptimisationFoam). In a CUDA build arrays are
// then managed memory and the host waits for the device after every kernel, so
// host loops see finished values; slower than device memory, but correct. Call
// it once, before the first Array is made.
extern bool hostVisibleArrays;
void setHostVisibleArrays();

// Debug check of the CPU backend (Linux): VELA_DEVICE_CHECK=1 makes it treat
// memory as a GPU build does. Array memory lies in pages that only kernels and
// the copies above may touch; any other access is a host loop using a device
// pointer, which crashes on a GPU. With tests/tools/heap_guard.cpp preloaded,
// kernels cannot touch memory from operator new either (a kernel using a host
// pointer). The run goes on after a finding; at its end the distinct places
// are listed on stderr and the exit status is 86. See docs/architecture.md.
#if defined(VELA_ENABLE_CUDA)
inline constexpr bool deviceCheckOn = false;
class KernelAccess {
public:
    explicit KernelAccess(bool = true) {}
};
#else
extern bool deviceCheckOn;
void kernelAccessBegin(bool kernel);
void kernelAccessEnd(bool kernel);
// While alive the calling code is a kernel (true) or a host<->device copy.
class KernelAccess {
public:
    explicit KernelAccess(bool kernel = true) : on_(deviceCheckOn), kernel_(kernel) {
        if (on_) kernelAccessBegin(kernel_);
    }
    ~KernelAccess() {
        if (on_) kernelAccessEnd(kernel_);
    }
    KernelAccess(const KernelAccess&) = delete;
    KernelAccess& operator=(const KernelAccess&) = delete;

private:
    bool on_, kernel_;
};
// Allocator of the CPU kernels' own work space (thread partial sums, "shared
// memory"), which is not host data for VELA_DEVICE_CHECK.
template <class T>
struct KernelAllocator {
    using value_type = T;
    KernelAllocator() = default;
    template <class U>
    KernelAllocator(const KernelAllocator<U>&) {}
    T* allocate(std::size_t n) {
        void* p = std::malloc(n * sizeof(T));
        if (!p) throw std::bad_alloc();
        return static_cast<T*>(p);
    }
    void deallocate(T* p, std::size_t) noexcept { std::free(p); }
    template <class U>
    bool operator==(const KernelAllocator<U>&) const {
        return true;
    }
    template <class U>
    bool operator!=(const KernelAllocator<U>&) const {
        return false;
    }
};
template <class T>
using KernelVector = std::vector<T, KernelAllocator<T>>;
#endif

// Host execution of device code. Inside a HostScope, Array::data() returns
// a host copy of the array (copied from the device at its first use in the
// scope), the Array copies read and write those copies, and parallel_for
// runs host-callable kernels (VELA_HD_LAMBDA) on the calling thread; at
// the end of the outermost scope the copies taken for writing go back to
// the device. Serial work that must run in order (one parcel after the
// other) is far faster on a CPU core than on one GPU thread. CPU builds can
// force it on (testing the bookkeeping) with VELA_HOST_SCOPE=1.
extern thread_local int hostModeDepth;
inline bool hostMode() { return hostModeDepth > 0; }
void* hostView(void* dev, std::size_t bytes, bool write);
void hostModeBegin();
void hostModeEnd();
// Whether HostScope(true) runs on the host in this build (CUDA builds, or
// VELA_HOST_SCOPE=1; VELA_HOST_SCOPE=0 turns it off).
bool hostScopeEnabled();
class HostScope {
public:
    explicit HostScope(bool on) : on_(on && hostScopeEnabled()) {
        if (on_) hostModeBegin();
    }
    ~HostScope() {
        if (on_) hostModeEnd();
    }
    HostScope(const HostScope&) = delete;
    HostScope& operator=(const HostScope&) = delete;
    bool active() const { return on_; }

private:
    bool on_;
};
}  // namespace mem

// Counts of work submitted from the host (for VELA_PROFILE): kernel
// launches, CUDA graph launches, and reductions the host waits for.
// Launches recorded into a graph are not counted; the graph launch is.
// Decomposed runs also count MPI collectives (global reductions, gathers),
// processor halo exchanges, and the wall time spent inside MPI calls.
struct ExecCounters {
    long long kernels = 0, graphs = 0, hostReductions = 0;
    long long graphNodeUpdates = 0;  // kernel nodes of automatic graphs pointed at new arguments
    long long mpiCollectives = 0, haloExchanges = 0;
    double mpiSeconds = 0;
};
inline ExecCounters& execCounters() {
    static thread_local ExecCounters c;
    return c;
}

// Automatic graphs (vela/core/exec.hpp, src/core/deferred.cpp): kernel
// launches are queued and flushed, in order, before anything that needs
// the device up to date; repeated launch sequences replay as CUDA graphs.
// VELA_AUTO_GRAPH=0 turns this off, =1 forces it on (on the CPU backend it
// is off unless forced: there it only tests the queueing). By default it
// is on for meshes of up to VELA_AUTO_GRAPH_CELLS cells (300000), where
// per-launch host cost matters; larger meshes keep the GPU busy anyway.
namespace detail {
bool autoGraphEnabled();
void flushDeferredLaunches();
}  // namespace detail
// Largest cell count of the meshes in use (FvContext reports it).
void autoGraphHint(long long nCells);

// Per-kernel timing for VELA_PROFILE=2: each launch (and each allocation and
// copy) waits for the device and its wall time is accumulated under `name`
// (a mangled type name for kernels). Slows the run down; for diagnosis only.
namespace prof {
// VELA_PROFILE level (0 when unset).
int level();
// VELA_PROFILE >= 2: every launch and copy waits for the device and is timed.
bool kernelTiming();
// VELA_PROFILE >= 3: CapturedGraph runs its launches directly instead of
// replaying a graph, so the kernels inside appear in the timing table.
bool graphsDisabled();
// While alive (and kernel timing is on), timed operations are recorded as
// "tag: name", e.g. per multigrid level.
class ScopedTag {
public:
    explicit ScopedTag(std::string tag);
    ~ScopedTag();
    ScopedTag(const ScopedTag&) = delete;
    ScopedTag& operator=(const ScopedTag&) = delete;

private:
    bool active_ = false;
    std::string previous_;
};
void record(const char* name, double seconds);
// Writes the `top` entries with the largest total time.
void report(std::ostream& os, double perDivisor, const char* perWhat, int top = 60);
}  // namespace prof

// Non-owning view passed by value into kernels.
template <class T>
struct Span {
    T* ptr{nullptr};
    label n{0};

    Span() = default;
    VELA_HD Span(T* p, label size) : ptr(p), n(size) {}
    // Span<T> converts to Span<const T>.
    template <class U, class = std::enable_if_t<std::is_same_v<const U, T>>>
    VELA_HD Span(const Span<U>& o) : ptr(o.ptr), n(o.n) {}

    VELA_HD T& operator[](label i) const { return ptr[i]; }
    VELA_HD label size() const { return n; }
    VELA_HD T* data() const { return ptr; }
};

// Owning, move-only array in backend memory. Contents are only accessible on
// the host through explicit copies, which keeps host<->device traffic visible
// in the code.
template <class T>
class Array {
public:
    Array() = default;
    explicit Array(label n) { resize(n); }
    explicit Array(const std::vector<T>& host) { assign(host); }

    Array(const Array&) = delete;
    Array& operator=(const Array&) = delete;
    Array(Array&& o) noexcept : ptr_(std::exchange(o.ptr_, nullptr)), n_(std::exchange(o.n_, 0)) {}
    Array& operator=(Array&& o) noexcept {
        if (this != &o) {
            release();
            ptr_ = std::exchange(o.ptr_, nullptr);
            n_ = std::exchange(o.n_, 0);
        }
        return *this;
    }
    ~Array() { release(); }

    void resize(label n) {
        if (n == n_) return;
        release();
        if (n > 0) ptr_ = static_cast<T*>(mem::allocate(sizeof(T) * static_cast<std::size_t>(n)));
        n_ = n;
    }

    void assign(const std::vector<T>& host) {
        resize(static_cast<label>(host.size()));
        if (n_ > 0) mem::copyHostToBackend(ptr_, host.data(), bytes());
    }

    std::vector<T> toHost() const {
        std::vector<T> out(static_cast<std::size_t>(n_));
        if (n_ > 0) mem::copyBackendToHost(out.data(), ptr_, bytes());
        return out;
    }

    Array clone() const {
        Array c(n_);
        if (n_ > 0) mem::copyBackendToBackend(c.ptr_, ptr_, bytes());
        return c;
    }

    label size() const { return n_; }
    bool empty() const { return n_ == 0; }
    std::size_t bytes() const { return sizeof(T) * static_cast<std::size_t>(n_); }
    T* data() { return ptr_ && mem::hostMode() ? static_cast<T*>(mem::hostView(ptr_, bytes(), true)) : ptr_; }
    const T* data() const {
        return ptr_ && mem::hostMode() ? static_cast<const T*>(mem::hostView(ptr_, bytes(), false)) : ptr_;
    }

    Span<T> span() { return {data(), n_}; }
    Span<const T> span() const { return {data(), n_}; }
    Span<const T> cspan() const { return {data(), n_}; }

private:
    void release() noexcept {
        if (ptr_) mem::deallocate(ptr_);
        ptr_ = nullptr;
        n_ = 0;
    }

    T* ptr_{nullptr};
    label n_{0};
};

}  // namespace vela
