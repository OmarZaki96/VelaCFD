// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Execution layer: the only place that knows how a loop is launched.
//
//   parallel_for(n, VELA_LAMBDA(label i) { ... });
//   scalar s = parallel_sum<scalar>(n, VELA_LAMBDA(label i) { return ...; });
//
// With the CUDA backend the lambda becomes a kernel (one thread per index,
// grid-stride loop). With the CPU backend it is an OpenMP loop. Numerics code
// is therefore written once, and the CPU build serves as a reference for
// testing on machines without a GPU.

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#include "vela/core/case_local.hpp"
#include "vela/core/config.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/memory.hpp"

#if !defined(VELA_ENABLE_CUDA) && defined(_OPENMP)
#include <omp.h>
#endif

#if defined(VELA_ENABLE_CUDA) && !defined(__CUDACC__)
#error "Files that launch kernels must be compiled as CUDA: add them with vela_cuda_sources() in CMake."
#endif

#if defined(VELA_ENABLE_CUDA)
#include <cuda_runtime.h>

#include "vela/core/cuda_check.hpp"
// Conditional graph nodes (a device-side while loop) need CUDA 12.4.
#if CUDART_VERSION >= 12040
#define VELA_CONDITIONAL_GRAPHS 1
#endif
#endif

namespace vela {

// Launch wrappers are always inlined into their caller. A __host__
// __device__ lambda (nvcc's __nv_hdl_wrapper_t) is copied through helpers
// that are local to the translation unit that created it; a wrapper
// instantiated in several translation units (a lambda in an inline header
// function) is a weak symbol, and the linker may keep the copy from a unit
// whose helpers were never set, which then calls a null pointer.
#if defined(__GNUC__) || defined(__clang__)
#define VELA_LAUNCH_INLINE __attribute__((always_inline)) inline
#else
#define VELA_LAUNCH_INLINE inline
#endif

#if defined(VELA_ENABLE_CUDA)
namespace detail {
// A device-only kernel (VELA_LAMBDA) launched inside a mem::HostScope: a
// logic error (its captured pointers are host copies). Throws.
[[noreturn]] void hostScopeDeviceKernel();
template <class F>
__global__ void parallelForKernel(label n, F f) {
    const label stride = static_cast<label>(blockDim.x * gridDim.x);
    for (label i = static_cast<label>(blockIdx.x * blockDim.x + threadIdx.x); i < n; i += stride) {
        f(i);
    }
}
inline constexpr int blockSize = 256;

// Stream that parallel_for and the reductions launch on: the legacy default
// stream, except while a CapturedGraph records.
inline cudaStream_t& currentStream() {
    static thread_local cudaStream_t s = nullptr;
    return s;
}
// Reductions use at most this many blocks; each writes one partial result,
// which the host combines in block order (deterministic for a fixed n).
inline constexpr int maxReduceBlocks = 1024;

// Device buffer for the partial results and pinned host buffer for their
// copy, allocated once per process (enough for 48-byte values).
inline constexpr int maxReduceBytes = 48;
inline void* reduceDeviceBuffer() {
    static thread_local void* p = [] {
        void* q = nullptr;
        VELA_CUDA_CHECK(cudaMalloc(&q, maxReduceBlocks * maxReduceBytes));
        return q;
    }();
    return p;
}
inline void* reduceHostBuffer() {
    static thread_local void* p = [] {
        void* q = nullptr;
        VELA_CUDA_CHECK(cudaMallocHost(&q, maxReduceBlocks * maxReduceBytes));
        return q;
    }();
    return p;
}

template <class T, class F, class Op>
__global__ void reduceKernel(label n, F f, Op op, T init, T* partial) {
    __shared__ alignas(16) unsigned char smem[blockSize * sizeof(T)];
    T* sh = reinterpret_cast<T*>(smem);
    T acc = init;
    const label stride = static_cast<label>(blockDim.x * gridDim.x);
    for (label i = static_cast<label>(blockIdx.x * blockDim.x + threadIdx.x); i < n; i += stride) acc = op(acc, f(i));
    sh[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockSize / 2; s > 0; s >>= 1) {
        if (static_cast<int>(threadIdx.x) < s) sh[threadIdx.x] = op(sh[threadIdx.x], sh[threadIdx.x + s]);
        __syncthreads();
    }
    if (threadIdx.x == 0) partial[blockIdx.x] = sh[0];
}

// One kernel, one small device-to-host copy and no allocation (unlike
// thrust::transform_reduce, which allocates temporary storage per call).
template <class T, class F, class Op>
VELA_LAUNCH_INLINE T reduce(label n, F f, Op op, T init) {
    static_assert(sizeof(T) <= maxReduceBytes, "reduction value type too large");
    const long long blocks = (static_cast<long long>(n) + blockSize - 1) / blockSize;
    const int grid = static_cast<int>(blocks < maxReduceBlocks ? blocks : maxReduceBlocks);
    T* dev = static_cast<T*>(reduceDeviceBuffer());
    T* host = static_cast<T*>(reduceHostBuffer());
    reduceKernel<T><<<grid, blockSize, 0, currentStream()>>>(n, f, op, init, dev);
    VELA_CUDA_CHECK(cudaGetLastError());
    VELA_CUDA_CHECK(cudaMemcpy(host, dev, sizeof(T) * static_cast<std::size_t>(grid), cudaMemcpyDeviceToHost));
    // Same combination order as the last block of reduceToKernel.
    T acc[blockSize];
    for (int t = 0; t < blockSize; ++t) {
        acc[t] = init;
        for (int b = t; b < grid; b += blockSize) acc[t] = op(acc[t], host[b]);
    }
    for (int s = blockSize / 2; s > 0; s >>= 1) {
        for (int t = 0; t < s; ++t) acc[t] = op(acc[t], acc[t + s]);
    }
    return acc[0];
}

// Counter of finished blocks for reduceToKernel; the last block resets it.
inline unsigned* reduceCounter() {
    static thread_local unsigned* p = [] {
        void* q = nullptr;
        VELA_CUDA_CHECK(cudaMalloc(&q, sizeof(unsigned)));
        VELA_CUDA_CHECK(cudaMemset(q, 0, sizeof(unsigned)));
        return static_cast<unsigned*>(q);
    }();
    return p;
}

// Load bypassing the (non-coherent) L1 cache, for values other blocks wrote.
template <class T>
__device__ T loadCoherent(const T* p) {
    static_assert(sizeof(T) % sizeof(int) == 0, "reduction value size must be a multiple of 4 bytes");
    T r;
    const volatile int* src = reinterpret_cast<const volatile int*>(p);
    int* dst = reinterpret_cast<int*>(&r);
    for (unsigned k = 0; k < sizeof(T) / sizeof(int); ++k) dst[k] = src[k];
    return r;
}

// Like reduceKernel, but the last block to finish combines the partial
// results and writes *out: thread t sums partials t, t+blockSize, ... and
// the block then combines those as a tree (the order reduce() uses on the
// host). A single thread combining up to 1024 partials took ~200 us.
template <class T, class F, class Op>
__global__ void reduceToKernel(label n, F f, Op op, T init, T* partial, unsigned* counter, T* out) {
    __shared__ alignas(16) unsigned char smem[blockSize * sizeof(T)];
    __shared__ bool last;
    T* sh = reinterpret_cast<T*>(smem);
    T acc = init;
    const label stride = static_cast<label>(blockDim.x * gridDim.x);
    for (label i = static_cast<label>(blockIdx.x * blockDim.x + threadIdx.x); i < n; i += stride) acc = op(acc, f(i));
    sh[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockSize / 2; s > 0; s >>= 1) {
        if (static_cast<int>(threadIdx.x) < s) sh[threadIdx.x] = op(sh[threadIdx.x], sh[threadIdx.x + s]);
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        partial[blockIdx.x] = sh[0];
        __threadfence();
        last = atomicAdd(counter, 1u) == gridDim.x - 1;
    }
    __syncthreads();
    if (!last) return;
    __threadfence();
    T r = init;
    for (unsigned b = threadIdx.x; b < gridDim.x; b += blockSize) r = op(r, loadCoherent(partial + b));
    sh[threadIdx.x] = r;
    __syncthreads();
    for (int s = blockSize / 2; s > 0; s >>= 1) {
        if (static_cast<int>(threadIdx.x) < s) sh[threadIdx.x] = op(sh[threadIdx.x], sh[threadIdx.x + s]);
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        *out = sh[0];
        *counter = 0;
    }
}

template <class T, class F, class Op>
VELA_LAUNCH_INLINE void reduceTo(label n, F f, Op op, T init, T* out) {
    static_assert(sizeof(T) <= maxReduceBytes, "reduction value type too large");
    const long long blocks = (static_cast<long long>(n) + blockSize - 1) / blockSize;
    const int grid = static_cast<int>(blocks < 1 ? 1 : (blocks < maxReduceBlocks ? blocks : maxReduceBlocks));
    reduceToKernel<T><<<grid, blockSize, 0, currentStream()>>>(n, f, op, init, static_cast<T*>(reduceDeviceBuffer()),
                                                               reduceCounter(), out);
    VELA_CUDA_CHECK(cudaGetLastError());
}

struct SumOp {
    template <class T>
    VELA_HD T operator()(const T& a, const T& b) const {
        return a + b;
    }
};
struct MaxOp {
    template <class T>
    VELA_HD T operator()(const T& a, const T& b) const {
        return a < b ? b : a;
    }
};
}  // namespace detail
#endif

namespace detail {
// The current stream as an opaque handle (null on the CPU backend).
inline void* streamHandle() {
#if defined(VELA_ENABLE_CUDA)
    return currentStream();
#else
    return nullptr;
#endif
}

// Recorded graphs (CapturedGraph, DeviceLoop) are recorded again after
// invalidateGraphs(): called when structures that their keys do not
// describe change (the matrix addressing of a moving mesh).
inline std::uint64_t& graphEpoch() {
    static thread_local std::uint64_t e = 0;
    return e;
}
inline void invalidateGraphs() { ++graphEpoch(); }

inline bool capturing() {
#if defined(VELA_ENABLE_CUDA)
    return currentStream() != nullptr;
#else
    return false;
#endif
}

// Runs launch(); under VELA_PROFILE=2 (and not while recording a graph) waits
// for the device and records the time under the type name of F. Waiting
// before starting the clock too keeps work queued by anything untimed out
// of this operation's time.
template <class F, class L>
VELA_LAUNCH_INLINE auto profiled(L&& launch) {
    if (!prof::kernelTiming() || capturing()) {
        if constexpr (std::is_void_v<decltype(launch())>) {
            launch();
            if (mem::hostVisibleArrays && !capturing()) mem::synchronize();
            return;
        } else {
            return launch();  // a reduction: the host has waited for it
        }
    }
    mem::synchronize();
    const auto t0 = std::chrono::steady_clock::now();
    if constexpr (std::is_void_v<decltype(launch())>) {
        launch();
        mem::synchronize();
        prof::record(typeid(F).name(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    } else {
        auto r = launch();
        mem::synchronize();
        prof::record(typeid(F).name(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        return r;
    }
}

inline void countKernel() {
#if defined(VELA_ENABLE_CUDA)
    if (currentStream() != nullptr) return;  // being recorded into a graph
#endif
    ++execCounters().kernels;
}

}  // namespace detail

// A small value (bool, int, enum) for a kernel lambda to capture, padded
// to 8 bytes with zeros. A bare bool or int next to pointers leaves padding
// bytes in the lambda that hold whatever the stack held, which makes equal
// launches look different to automatic graphs (see below).
template <class T>
struct alignas(8) Word {
    static_assert(sizeof(T) < 8, "Word is for values smaller than 8 bytes");
    T v;
    unsigned char zero[8 - sizeof(T)] = {};
    VELA_HD operator T() const { return v; }
};

namespace detail {
// ---- Deferred launches (automatic graphs) ----
// While automatic graphs are on (autoGraphEnabled()), parallel_for,
// parallel_sum_to, single_block and parallel_blocks do not launch at once:
// each launch is queued as (launcher, n, a byte copy of the lambda).
// Everything that needs the device to be up to date first (copies to or
// from the host, reductions the host waits for, CapturedGraph and
// DeviceLoop launches, synchronize(), freeing device memory) flushes the
// queue first, in order; so does a queue of maxDeferredLaunches. A flushed
// sequence whose launchers, sizes and lambda bytes (every pointer and
// value the kernels get) equal those of a sequence flushed before is
// replayed as a CUDA graph, recorded the second time the sequence occurs;
// other sequences are launched one by one. Either way the same kernels run
// in the same order with the same arguments, so results are bit-identical:
// only the host's per-launch cost goes. See src/core/deferred.cpp.
using DeferredLauncher = void (*)(const void* lambda, label n);
// Points a recorded graph's kernel node at new lambda bytes (same kernel,
// same n): cudaGraphExecKernelNodeSetParams on (exec, node). Only launches
// that record exactly one kernel node have one (parallel_for); a sequence
// that differs from a recorded one only in such launches' arguments is
// replayed after updating those nodes. False if the driver refuses.
using DeferredUpdater = bool (*)(void* exec, void* node, const void* lambda, label n);
struct DeferredQueue {
    struct Item {
        DeferredLauncher launch;
        label n;
        std::size_t word;        // first word of the lambda's bytes in words
        DeferredUpdater update;  // null: the node cannot be updated in place
    };
    std::vector<Item> items;
    // Per item: the launcher, n and the lambda's size, then its bytes
    // (zero-padded to whole words): the signature that graphs are matched by.
    std::vector<std::uint64_t> words;
    bool flushing = false;
};
DeferredQueue& deferredQueue();
inline constexpr std::size_t maxDeferredLaunches = 128;

inline bool deferring() {
    return autoGraphEnabled() && !mem::hostVisibleArrays && !capturing() && !prof::kernelTiming() &&
           !prof::graphsDisabled() && !dist::hostBound() && !deferredQueue().flushing;
}

// Lambdas are queued as bytes, so only plain (trivially copyable) ones.
template <class P>
inline constexpr bool deferrable = std::is_trivially_copyable_v<P> && alignof(P) <= alignof(std::uint64_t);

template <class P>
void deferLaunch(DeferredLauncher launch, const P& p, label n, DeferredUpdater update = nullptr) {
    DeferredQueue& q = deferredQueue();
    const std::size_t w = q.words.size();
    q.words.resize(w + 2 + (sizeof(P) + 7) / 8, 0);
    q.words[w] = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(launch));
    q.words[w + 1] = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(n)) << 32) | sizeof(P);
    std::memcpy(q.words.data() + w + 2, &p, sizeof(P));
    q.items.push_back({launch, n, w + 2, update});
    if (q.items.size() >= maxDeferredLaunches) flushDeferredLaunches();
}

#if defined(VELA_ENABLE_CUDA)
// Cap the grid; the grid-stride loop covers the rest. 65535*256 threads is
// far more than enough to saturate any current GPU.
inline unsigned forGrid(label n) {
    const long long blocks = (static_cast<long long>(n) + blockSize - 1) / blockSize;
    return static_cast<unsigned>(blocks < 65535 ? blocks : 65535);
}
#endif

template <class F>
VELA_LAUNCH_INLINE void launchFor(label n, const F& f) {
#if defined(VELA_ENABLE_CUDA)
    parallelForKernel<<<forGrid(n), blockSize, 0, currentStream()>>>(n, f);
    VELA_CUDA_CHECK(cudaGetLastError());
#else
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
    const mem::KernelAccess access;
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
    for (label i = 0; i < n; ++i) f(i);
#endif
}
template <class F>
void deferredFor(const void* p, label n) {
    launchFor(n, *static_cast<const F*>(p));
}
// The kernel node launchFor records, with the lambda bytes at p.
template <class F>
bool deferredForUpdate(void* exec, void* node, const void* p, label n) {
#if defined(VELA_ENABLE_CUDA)
    cudaKernelNodeParams k{};
    k.func = reinterpret_cast<void*>(&parallelForKernel<F>);
    k.gridDim = dim3(forGrid(n));
    k.blockDim = dim3(blockSize);
    k.sharedMemBytes = 0;
    void* args[2] = {&n, const_cast<void*>(p)};
    k.kernelParams = args;
    return cudaGraphExecKernelNodeSetParams(static_cast<cudaGraphExec_t>(exec), static_cast<cudaGraphNode_t>(node),
                                            &k) == cudaSuccess;
#else
    // CPU backend: a replay runs the queue itself, so nothing to update.
    (void)exec;
    (void)node;
    (void)p;
    (void)n;
    return true;
#endif
}
}  // namespace detail

template <class F>
VELA_LAUNCH_INLINE void parallel_for(label n, F f) {
    if (n <= 0) return;
    if (mem::hostMode()) {
        // mem::HostScope: the kernel runs here, in order, on the host copies.
#if defined(VELA_ENABLE_CUDA)
        if constexpr (__nv_is_extended_host_device_lambda_closure_type(F)) {
            for (label i = 0; i < n; ++i) f(i);
        } else {
            detail::hostScopeDeviceKernel();
        }
#else
        for (label i = 0; i < n; ++i) f(i);
#endif
        return;
    }
    if constexpr (detail::deferrable<F>) {
        if (detail::deferring()) {
            detail::deferLaunch(&detail::deferredFor<F>, f, n, &detail::deferredForUpdate<F>);
            return;
        }
    }
    // Launched now: the launches queued before it go first (a lambda that is
    // not trivially copyable, such as a __host__ __device__ one, is not queued).
    if (!detail::capturing()) detail::flushDeferredLaunches();
    detail::countKernel();
    detail::profiled<F>([&] { detail::launchFor(n, f); });
}

// Sum of f(i) for i in [0, n). Deterministic for a fixed backend and n.
// T is a scalar type or a plain struct (at most 32 bytes) with T{} as zero
// and operator+; a struct is summed per member in the same order as a
// scalar would be on the CUDA backend.
template <class T, class F>
VELA_LAUNCH_INLINE T parallel_sum(label n, F f) {
#if defined(VELA_ENABLE_CUDA)
    if (mem::hostMode()) detail::hostScopeDeviceKernel();
#endif
    if (n <= 0) return T{};
    detail::flushDeferredLaunches();  // the host waits for the result: queued launches go first
    ++execCounters().hostReductions;
    return detail::profiled<F>([&] {
#if defined(VELA_ENABLE_CUDA)
        return detail::reduce<T>(n, f, detail::SumOp{}, T{});
#else
        // Per-thread partial sums combined in thread order: an OpenMP
        // reduction clause combines the partials in whatever order the
        // threads finish, which makes floating-point sums vary run to run.
        {
#if defined(_OPENMP)
            mem::KernelVector<T> part(static_cast<std::size_t>(omp_get_max_threads()), T{});
            const mem::KernelAccess access;
            const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel firstprivate(velaOmpFrame_)
            {
                T acc{};
#pragma omp for schedule(static)
                for (label i = 0; i < n; ++i) acc = acc + f(i);
                part[static_cast<std::size_t>(omp_get_thread_num())] = acc;
            }
            T r{};
            for (const T& q : part) r = r + q;
            return r;
#else
            const mem::KernelAccess access;
            T r{};
            for (label i = 0; i < n; ++i) r = r + f(i);
            return r;
#endif
        }
#endif
    });
}

// Max of f(i) for i in [0, n); returns `init` for empty ranges.
template <class T, class F>
VELA_LAUNCH_INLINE T parallel_max(label n, F f, T init) {
#if defined(VELA_ENABLE_CUDA)
    if (mem::hostMode()) detail::hostScopeDeviceKernel();
#endif
    if (n <= 0) return init;
    detail::flushDeferredLaunches();
    ++execCounters().hostReductions;
    return detail::profiled<F>([&] {
#if defined(VELA_ENABLE_CUDA)
        return detail::reduce<T>(n, f, detail::MaxOp{}, init);
#else
        T m = init;
        const mem::KernelAccess access;
        const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for reduction(max : m) schedule(static) firstprivate(velaOmpFrame_)
        for (label i = 0; i < n; ++i) {
            const T v = f(i);
            m = v > m ? v : m;
        }
        return m;
#endif
    });
}

// NS sums followed by 4 - NS maxima, for one parallel_sum instead of
// several reductions (each a host wait). Each sum member is added in the
// order parallel_sum adds a scalar and the maxima are exact, so the values
// equal those of separate parallel_sum / parallel_max calls (with init
// -max for the maxima).
template <int NS>
struct SumsMaxes {
    scalar v[4];
    VELA_HD SumsMaxes() {
        for (int d = 0; d < 4; ++d) v[d] = d < NS ? scalar(0) : -std::numeric_limits<scalar>::max();
    }
    VELA_HD SumsMaxes operator+(const SumsMaxes& o) const {
        SumsMaxes r;
        for (int d = 0; d < 4; ++d) {
            if (d < NS) {
                r.v[d] = v[d] + o.v[d];
            } else {
                r.v[d] = v[d] < o.v[d] ? o.v[d] : v[d];
            }
        }
        return r;
    }
};

// Sum of f(i) for i in [0, n), written to backend memory *out without the
// host waiting for it (no synchronisation; usable inside a CapturedGraph).
// Same value as parallel_sum. T must be a plain struct of 4-byte multiples
// with T{} as zero and operator+.
namespace detail {
template <class T, class F>
VELA_LAUNCH_INLINE void launchSumTo(label n, const F& f, T* out) {
#if defined(VELA_ENABLE_CUDA)
    reduceTo<T>(n, f, SumOp{}, T{}, out);
#elif defined(_OPENMP)
    // Per-thread partial sums, combined in thread order (deterministic).
    mem::KernelVector<T> part(static_cast<std::size_t>(omp_get_max_threads()), T{});
    const mem::KernelAccess access;
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel firstprivate(velaOmpFrame_)
    {
        T acc{};
#pragma omp for schedule(static)
        for (label i = 0; i < n; ++i) acc = acc + f(i);
        part[static_cast<std::size_t>(omp_get_thread_num())] = acc;
    }
    T r{};
    for (const T& p : part) r = r + p;
    *out = r;
#else
    const mem::KernelAccess access;
    T r{};
    for (label i = 0; i < n; ++i) r = r + f(i);
    *out = r;
#endif
}
template <class T, class F>
struct SumToArgs {
    F f;
    T* out;
};
template <class T, class F>
void deferredSumTo(const void* p, label n) {
    const auto& a = *static_cast<const SumToArgs<T, F>*>(p);
    launchSumTo<T>(n, a.f, a.out);
}
}  // namespace detail

template <class T, class F>
VELA_LAUNCH_INLINE void parallel_sum_to(label n, F f, T* out) {
#if defined(VELA_ENABLE_CUDA)
    if (mem::hostMode()) detail::hostScopeDeviceKernel();
#endif
    using Args = detail::SumToArgs<T, F>;
    if constexpr (detail::deferrable<Args>) {
        if (detail::deferring()) {
            detail::deferLaunch(&detail::deferredSumTo<T, F>, Args{f, out}, n);
            return;
        }
    }
    // Launched now: the launches queued before it go first (a lambda that is
    // not trivially copyable, such as a __host__ __device__ one, is not queued).
    if (!detail::capturing()) detail::flushDeferredLaunches();
    detail::countKernel();
#if defined(VELA_ENABLE_CUDA)
    detail::profiled<F>([&] { detail::launchSumTo<T>(n, f, out); });
#else
    detail::launchSumTo<T>(n, f, out);
#endif
}

// Sums over all processes of a decomposed run (vela/core/distributed.hpp);
// the same as parallel_sum / parallel_sum_to in serial runs. Use these for
// the reductions of a distributed linear system (residual norms, dot
// products). T must consist of scalars (scalar or a struct of scalars).
template <class T>
void globalSumInPlace(T* hostValue) {
    static_assert(sizeof(T) % sizeof(scalar) == 0, "global sums need scalar components");
    if (dist::active())
        dist::sumHook()(reinterpret_cast<scalar*>(hostValue), static_cast<int>(sizeof(T) / sizeof(scalar)));
}

template <class T, class F>
VELA_LAUNCH_INLINE T parallel_sum_global(label n, F f) {
    T r = parallel_sum<T>(n, f);
    globalSumInPlace(&r);
    return r;
}

// With device-resident exchanges (dist::deviceResident) the sum over the
// processes is queued on the device too; otherwise the device-resident
// result is read back, summed over the processes and written back, which
// waits for the device.
template <class T, class F>
VELA_LAUNCH_INLINE void parallel_sum_to_global(label n, F f, T* out) {
    parallel_sum_to<T>(n, f, out);
    if (!dist::active()) return;
#if defined(VELA_ENABLE_CUDA)
    if (dist::deviceResident()) {
        static_assert(sizeof(T) % sizeof(scalar) == 0, "global sums need scalar components");
        dist::deviceHooks()->sum(reinterpret_cast<scalar*>(out), static_cast<int>(sizeof(T) / sizeof(scalar)),
                                 detail::streamHandle());
        return;
    }
    T v;
    mem::copyBackendToHost(&v, out, sizeof(T));
    globalSumInPlace(&v);
    mem::copyHostToBackend(out, &v, sizeof(T));
#else
    const mem::KernelAccess access(false);
    globalSumInPlace(out);
#endif
}

// Thread context of single_block(): one thread block that runs a whole
// sequence of small loops with block-wide barriers between them instead of
// one kernel launch per loop. On the CPU backend it is a single "thread"
// and the barriers are no-ops, so the same code runs on both backends.
class BlockContext {
public:
    // Threads of a single_block() launch (power of two; at most 64 registers
    // per thread are available at this size).
    static constexpr int maxThreads = 512;

    VELA_HD label thread() const {
#if defined(__CUDA_ARCH__)
        return static_cast<label>(threadIdx.x);
#else
        return 0;
#endif
    }
    VELA_HD label nThreads() const {
#if defined(__CUDA_ARCH__)
        return static_cast<label>(blockDim.x);
#else
        return 1;
#endif
    }
    // Barrier: every write before it is visible to every thread after it.
    VELA_HD void sync() const {
#if defined(__CUDA_ARCH__)
        __syncthreads();
#endif
    }
    // g(i) for i in [0, n) spread over the threads, followed by sync().
    template <class G>
    VELA_HD void forEach(label n, G&& g) const {
        for (label i = thread(); i < n; i += nThreads()) g(i);
        sync();
    }
    // Combines one value per thread with op in a fixed order (deterministic
    // for a fixed block size); every thread gets the result. T must be at
    // most 16 bytes.
    template <class T, class Op>
    VELA_HD T reduce(const T& v, Op op) const {
#if defined(__CUDA_ARCH__)
        static_assert(sizeof(T) <= 16, "block reduction value too large");
        __shared__ alignas(16) unsigned char smem[maxThreads * 16];
        T* sh = reinterpret_cast<T*>(smem);
        const int t = threadIdx.x;
        sh[t] = v;
        __syncthreads();
        for (int s = blockDim.x / 2; s > 0; s >>= 1) {
            if (t < s) sh[t] = op(sh[t], sh[t + s]);
            __syncthreads();
        }
        const T r = sh[0];
        __syncthreads();  // sh may be reused by the next reduction
        return r;
#else
        (void)op;
        return v;
#endif
    }
};

#if defined(VELA_ENABLE_CUDA)
namespace detail {
template <class F>
__global__ void __launch_bounds__(BlockContext::maxThreads) singleBlockKernel(F f) {
    f(BlockContext{});
}
}  // namespace detail
#endif

// Runs f(const BlockContext&) once on a single thread block. Meant for
// chains of loops over a few thousand items, where per-launch latency
// (several microseconds) would dominate the work. Does not synchronise with
// the host, so it can be recorded in a CapturedGraph.
namespace detail {
template <class F>
VELA_LAUNCH_INLINE void launchSingleBlock(const F& f) {
#if defined(VELA_ENABLE_CUDA)
    singleBlockKernel<<<1, BlockContext::maxThreads, 0, currentStream()>>>(f);
    VELA_CUDA_CHECK(cudaGetLastError());
#else
    const mem::KernelAccess access;
    f(BlockContext{});
#endif
}
template <class F>
void deferredSingleBlock(const void* p, label) {
    launchSingleBlock(*static_cast<const F*>(p));
}
}  // namespace detail

// Like single_block, with `bytes` of dynamic shared memory: f(const
// BlockContext&, unsigned char* buffer). On the CPU backend the buffer is
// host memory. Never deferred (launched at once, or recorded when a graph
// is being captured). Use maxSingleBlockSharedBytes() for the limit.
#if defined(VELA_ENABLE_CUDA)
namespace detail {
template <class F>
__global__ void __launch_bounds__(BlockContext::maxThreads) singleBlockDynKernel(F f) {
    extern __shared__ __align__(16) unsigned char dynSmem[];
    f(BlockContext{}, dynSmem);
}
}  // namespace detail
#endif

// Dynamic shared memory one single_block_shared kernel may use on this
// device (the opt-in limit, less what BlockContext and a margin need).
inline std::size_t maxSingleBlockSharedBytes() {
#if defined(VELA_ENABLE_CUDA)
    static const std::size_t m = [] {
        int dev = 0, v = 0;
        if (cudaGetDevice(&dev) != cudaSuccess ||
            cudaDeviceGetAttribute(&v, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev) != cudaSuccess) {
            (void)cudaGetLastError();
            return std::size_t(0);
        }
        const std::size_t reserved = BlockContext::maxThreads * 16 + 1024;
        return v > static_cast<int>(reserved) ? static_cast<std::size_t>(v) - reserved : std::size_t(0);
    }();
    return m;
#else
    return std::size_t(1) << 30;
#endif
}

template <class F>
void single_block_shared(std::size_t bytes, F f) {
    if (!detail::capturing()) detail::flushDeferredLaunches();
    detail::countKernel();
    detail::profiled<F>([&] {
#if defined(VELA_ENABLE_CUDA)
        static thread_local std::size_t attr = 0;  // largest size the kernel was enabled for
        if (bytes > attr) {
            // Allowed while a graph is being recorded (relaxed capture mode).
            cudaStreamCaptureMode mode = cudaStreamCaptureModeRelaxed;
            cudaThreadExchangeStreamCaptureMode(&mode);
            const cudaError_t e = cudaFuncSetAttribute(
                detail::singleBlockDynKernel<F>, cudaFuncAttributeMaxDynamicSharedMemorySize, static_cast<int>(bytes));
            cudaThreadExchangeStreamCaptureMode(&mode);
            VELA_CUDA_CHECK(e);
            attr = bytes;
        }
        detail::singleBlockDynKernel<<<1, BlockContext::maxThreads, bytes, detail::currentStream()>>>(f);
        VELA_CUDA_CHECK(cudaGetLastError());
#else
        static thread_local mem::KernelVector<std::uint64_t> buffer;
        if (buffer.size() * 8 < bytes) buffer.resize((bytes + 7) / 8);
        const mem::KernelAccess access;
        f(BlockContext{}, reinterpret_cast<unsigned char*>(buffer.data()));
#endif
    });
}

template <class F>
VELA_LAUNCH_INLINE void single_block(F f) {
#if defined(VELA_ENABLE_CUDA)
    if (mem::hostMode()) detail::hostScopeDeviceKernel();
#endif
    if constexpr (detail::deferrable<F>) {
        if (detail::deferring()) {
            detail::deferLaunch(&detail::deferredSingleBlock<F>, f, 1);
            return;
        }
    }
    // Launched now: the launches queued before it go first (a lambda that is
    // not trivially copyable, such as a __host__ __device__ one, is not queued).
    if (!detail::capturing()) detail::flushDeferredLaunches();
    detail::countKernel();
    detail::profiled<F>([&] { detail::launchSingleBlock(f); });
}

#if defined(VELA_ENABLE_CUDA)
namespace detail {
template <class F>
__global__ void __launch_bounds__(BlockContext::maxThreads) blocksKernel(F f) {
    f(BlockContext{}, static_cast<label>(blockIdx.x));
}
}  // namespace detail
#endif

// Runs f(const BlockContext&, label block) for block = 0..nBlocks-1, one
// thread block each (BlockContext::maxThreads threads). Blocks run
// concurrently and must not depend on each other's writes. On the CPU
// backend each block is one OpenMP iteration.
namespace detail {
template <class F>
VELA_LAUNCH_INLINE void launchBlocks(label nBlocks, const F& f) {
#if defined(VELA_ENABLE_CUDA)
    blocksKernel<<<static_cast<unsigned>(nBlocks), BlockContext::maxThreads, 0, currentStream()>>>(f);
    VELA_CUDA_CHECK(cudaGetLastError());
#else
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
    const mem::KernelAccess access;
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
    for (label j = 0; j < nBlocks; ++j) f(BlockContext{}, j);
#endif
}
template <class F>
void deferredBlocks(const void* p, label n) {
    launchBlocks(n, *static_cast<const F*>(p));
}
}  // namespace detail

template <class F>
VELA_LAUNCH_INLINE void parallel_blocks(label nBlocks, F f) {
#if defined(VELA_ENABLE_CUDA)
    if (mem::hostMode()) detail::hostScopeDeviceKernel();
#endif
    if (nBlocks <= 0) return;
    if constexpr (detail::deferrable<F>) {
        if (detail::deferring()) {
            detail::deferLaunch(&detail::deferredBlocks<F>, f, nBlocks);
            return;
        }
    }
    // Launched now: the launches queued before it go first (a lambda that is
    // not trivially copyable, such as a __host__ __device__ one, is not queued).
    if (!detail::capturing()) detail::flushDeferredLaunches();
    detail::countKernel();
    detail::profiled<F>([&] { detail::launchBlocks(nBlocks, f); });
}

// Like parallel_blocks, with `bytes` of dynamic shared memory per block:
// f(const BlockContext&, label block, unsigned char* buffer). On the CPU
// backend each OpenMP thread has its own buffer. Never deferred (launched
// at once, or recorded when a graph is being captured). bytes must not
// exceed maxSingleBlockSharedBytes(). threads: threads per block (a
// multiple of 32, at most BlockContext::maxThreads; BlockContext::reduce
// needs a power of two).
#if defined(VELA_ENABLE_CUDA)
namespace detail {
template <class F>
__global__ void __launch_bounds__(BlockContext::maxThreads) blocksDynKernel(F f) {
    extern __shared__ __align__(16) unsigned char dynSmem[];
    f(BlockContext{}, static_cast<label>(blockIdx.x), dynSmem);
}
}  // namespace detail
#endif

template <class F>
void parallel_blocks_shared(label nBlocks, std::size_t bytes, F f, int threads = BlockContext::maxThreads) {
    if (nBlocks <= 0) return;
    if (!detail::capturing()) detail::flushDeferredLaunches();
    detail::countKernel();
    detail::profiled<F>([&] {
#if defined(VELA_ENABLE_CUDA)
        static thread_local std::size_t attr = 0;  // largest size the kernel was enabled for
        if (bytes > attr) {
            cudaStreamCaptureMode mode = cudaStreamCaptureModeRelaxed;
            cudaThreadExchangeStreamCaptureMode(&mode);
            const cudaError_t e = cudaFuncSetAttribute(
                detail::blocksDynKernel<F>, cudaFuncAttributeMaxDynamicSharedMemorySize, static_cast<int>(bytes));
            cudaThreadExchangeStreamCaptureMode(&mode);
            VELA_CUDA_CHECK(e);
            attr = bytes;
        }
        detail::blocksDynKernel<<<static_cast<unsigned>(nBlocks), static_cast<unsigned>(threads), bytes,
                                  detail::currentStream()>>>(f);
        VELA_CUDA_CHECK(cudaGetLastError());
#else
        const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
        const mem::KernelAccess access;
#pragma omp parallel firstprivate(velaOmpFrame_)
        {
            mem::KernelVector<std::uint64_t> buffer((bytes + 7) / 8);
#pragma omp for schedule(static)
            for (label j = 0; j < nBlocks; ++j) f(BlockContext{}, j, reinterpret_cast<unsigned char*>(buffer.data()));
        }
        (void)threads;
#endif
    });
}

// Records a fixed sequence of parallel_for / parallel_sum_to launches once
// as a CUDA graph and replays it, which removes the per-launch CPU cost
// (several microseconds per kernel, dominant for small kernels). The
// sequence is recorded again whenever `key` (the pointers and sizes the
// launches depend on) changes. The recorded code must not synchronise with
// the host (no parallel_sum, parallel_max or copies to the host). On the
// CPU backend run() simply calls the function.
class CapturedGraph {
public:
    CapturedGraph() = default;
    CapturedGraph(const CapturedGraph&) = delete;
    CapturedGraph& operator=(const CapturedGraph&) = delete;
    ~CapturedGraph() { reset(); }

    template <class F>
    void run(const std::vector<const void*>& key, F&& record) {
        if (!detail::capturing()) detail::flushDeferredLaunches();
#if defined(VELA_ENABLE_CUDA)
        // Inside another recording (a DeviceLoop body) the launches simply
        // become part of that graph.
        if (prof::graphsDisabled() || dist::hostBound() || detail::capturing()) {
            record();
            return;
        }
        if (!exec_ || key != key_ || epoch_ != detail::graphEpoch()) {
            capture(std::forward<F>(record));
            key_ = key;
            epoch_ = detail::graphEpoch();
        }
        detail::profiled<CapturedGraph>([&] { VELA_CUDA_CHECK(cudaGraphLaunch(exec_, nullptr)); });
        ++execCounters().graphs;
#else
        (void)key;
        record();
#endif
    }

    void reset() noexcept {
#if defined(VELA_ENABLE_CUDA)
        if (exec_) cudaGraphExecDestroy(exec_);
        exec_ = nullptr;
#endif
        key_.clear();
    }

private:
#if defined(VELA_ENABLE_CUDA)
    template <class F>
    void capture(F&& record) {
        static thread_local cudaStream_t stream = [] {
            cudaStream_t q = nullptr;
            VELA_CUDA_CHECK(cudaStreamCreateWithFlags(&q, cudaStreamNonBlocking));
            return q;
        }();
        // Allocate the reduction buffers now: allocation is not allowed while capturing.
        detail::reduceDeviceBuffer();
        detail::reduceCounter();
        cudaGraph_t graph = nullptr;
        VELA_CUDA_CHECK(cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal));
        detail::currentStream() = stream;
        try {
            record();
        } catch (...) {
            // A failed call inside the recording invalidates the capture:
            // EndCapture then fails and returns no graph to destroy.
            detail::currentStream() = nullptr;
            if (cudaStreamEndCapture(stream, &graph) == cudaSuccess && graph) cudaGraphDestroy(graph);
            (void)cudaGetLastError();
            reset();
            throw;
        }
        detail::currentStream() = nullptr;
        VELA_CUDA_CHECK(cudaStreamEndCapture(stream, &graph));
        if (exec_) {
            cudaGraphExecUpdateResultInfo info;
            if (cudaGraphExecUpdate(exec_, graph, &info) != cudaSuccess) {
                (void)cudaGetLastError();
                cudaGraphExecDestroy(exec_);
                exec_ = nullptr;
            }
        }
        if (!exec_) VELA_CUDA_CHECK(cudaGraphInstantiate(&exec_, graph, 0));
        VELA_CUDA_CHECK(cudaGraphDestroy(graph));
    }
    cudaGraphExec_t exec_ = nullptr;
#endif
    std::vector<const void*> key_;
    [[maybe_unused]] std::uint64_t epoch_ = 0;  // graphEpoch() at the last recording (device builds)
};

// Switch of a DeviceLoop, set at the end of each iteration by one thread
// of the body's last kernel: set(true) runs another iteration.
struct LoopControl {
    int* flag = nullptr;  // backend memory
#if defined(VELA_CONDITIONAL_GRAPHS)
    cudaGraphConditionalHandle handle{};
    bool hasHandle = false;
#endif
    VELA_HD void set(bool more) const {
        *flag = more ? 1 : 0;
#if defined(VELA_CONDITIONAL_GRAPHS) && defined(__CUDA_ARCH__)
        if (hasHandle) cudaGraphSetConditional(handle, more ? 1u : 0u);
#endif
    }
};

namespace detail {
// Body of DeviceLoop's self-test: count iterations, stop after three.
inline void deviceLoopSelfTestStep(int* count, const LoopControl& ctl) {
    parallel_for(
        1, VELA_LAMBDA(label) {
            const int c = ++*count;
            ctl.set(c < 3);
        });
}
}  // namespace detail

// An iterative solver loop that runs without the host: body(ctl) records
// one iteration (parallel_for / parallel_sum_to / single_block launches
// only, no host synchronisation) and decides on the device whether to go
// on. With CUDA 12.4+ the loop is one graph with a conditional while node,
// launched once per solve; elsewhere (CPU backend, older CUDA, or
// VELA_PROFILE=3) the host runs the body and reads the switch after each
// iteration. The body always runs at least once (do-while). It is recorded
// again whenever `key` changes.
class DeviceLoop {
public:
    DeviceLoop() = default;
    DeviceLoop(const DeviceLoop&) = delete;
    DeviceLoop& operator=(const DeviceLoop&) = delete;
    ~DeviceLoop() { reset(); }

    template <class F>
    void run(const std::vector<const void*>& key, F&& body) {
        if (!detail::capturing()) detail::flushDeferredLaunches();
        if (flag_.size() == 0) flag_ = Array<int>(1);
#if defined(VELA_CONDITIONAL_GRAPHS)
        if (!prof::graphsDisabled() && !dist::hostBound() && !detail::capturing() && supported()) {
            if (!exec_ || key != key_ || epoch_ != detail::graphEpoch()) {
                key_.clear();
                if (!build(body)) {
                    unsupported() = true;
                } else {
                    key_ = key;
                    epoch_ = detail::graphEpoch();
                }
            }
            if (exec_) {
                detail::profiled<DeviceLoop>([&] { VELA_CUDA_CHECK(cudaGraphLaunch(exec_, nullptr)); });
                ++execCounters().graphs;
                return;
            }
        }
#else
        (void)key;
#endif
        LoopControl ctl;
        ctl.flag = flag_.data();
        int more = 1;
        // Without conditional nodes each iteration is still one recorded
        // graph (one launch and one read of the switch per iteration).
        const bool graph = !prof::graphsDisabled() && !dist::hostBound() && !detail::capturing();
        do {
            if (graph) {
                bodyGraph_.run(key, [&] { body(static_cast<const LoopControl&>(ctl)); });
            } else {
                body(static_cast<const LoopControl&>(ctl));
            }
            mem::copyBackendToHost(&more, flag_.data(), sizeof(int));
        } while (more != 0);
    }

    void reset() noexcept {
#if defined(VELA_CONDITIONAL_GRAPHS)
        if (exec_) cudaGraphExecDestroy(exec_);
        exec_ = nullptr;
#endif
        key_.clear();
        bodyGraph_.reset();
    }

private:
    Array<int> flag_;
    std::vector<const void*> key_;
    [[maybe_unused]] std::uint64_t epoch_ = 0;  // graphEpoch() at the last recording (device builds)
    CapturedGraph bodyGraph_;                   // body of the host-driven loop
#if defined(VELA_CONDITIONAL_GRAPHS)
    cudaGraphExec_t exec_ = nullptr;

    static bool& unsupported() {
        static thread_local bool u = false;
        return u;
    }
    static bool supported() {
        // Driver 12.4+ and a self-test: a loop that must stop after exactly
        // three iterations (virtualised drivers may lack conditional nodes
        // or run them wrongly; the host loop is used then).
        static const bool ok = [] {
            int v = 0;
            if (cudaDriverGetVersion(&v) != cudaSuccess || v < 12040) return false;
            DeviceLoop probe;
            probe.flag_ = Array<int>(2);
            int zero[2] = {1, 0};
            mem::copyHostToBackend(probe.flag_.data(), zero, sizeof(zero));
            int* count = probe.flag_.data() + 1;
            auto body = [count](const LoopControl& ctl) { detail::deviceLoopSelfTestStep(count, ctl); };
            if (!probe.build(body)) return false;
            if (cudaGraphLaunch(probe.exec_, nullptr) != cudaSuccess || cudaDeviceSynchronize() != cudaSuccess) {
                (void)cudaGetLastError();
                return false;
            }
            int out[2] = {0, 0};
            mem::copyBackendToHost(out, probe.flag_.data(), sizeof(out));
            return out[1] == 3 && out[0] == 0;
        }();
        return ok && !unsupported();
    }

    // Records the body into the body graph of a while node. Returns false
    // (leaving no graph) if the driver refuses any step.
    template <class F>
    bool build(F& body) {
        static thread_local cudaStream_t stream = [] {
            cudaStream_t q = nullptr;
            VELA_CUDA_CHECK(cudaStreamCreateWithFlags(&q, cudaStreamNonBlocking));
            return q;
        }();
        detail::reduceDeviceBuffer();
        detail::reduceCounter();
        reset();
        cudaGraph_t graph = nullptr;
        if (cudaGraphCreate(&graph, 0) != cudaSuccess) return fail(graph, "create");
        LoopControl ctl;
        ctl.flag = flag_.data();
        ctl.hasHandle = true;
        if (cudaGraphConditionalHandleCreate(&ctl.handle, graph, 1, cudaGraphCondAssignDefault) != cudaSuccess) {
            return fail(graph, "handle");
        }
        cudaGraphNodeParams p{};
        p.type = cudaGraphNodeTypeConditional;
        p.conditional.handle = ctl.handle;
        p.conditional.type = cudaGraphCondTypeWhile;
        p.conditional.size = 1;
        cudaGraphNode_t node = nullptr;
        if (cudaGraphAddNode(&node, graph, nullptr, 0, &p) != cudaSuccess) return fail(graph, "add node");
        cudaGraph_t bodyGraph = p.conditional.phGraph_out[0];
        if (cudaStreamBeginCaptureToGraph(stream, bodyGraph, nullptr, nullptr, 0, cudaStreamCaptureModeThreadLocal) !=
            cudaSuccess) {
            return fail(graph, "begin capture");
        }
        detail::currentStream() = stream;
        try {
            body(static_cast<const LoopControl&>(ctl));
        } catch (...) {
            // Destroy the parent graph only if the body capture ended
            // cleanly: after an invalidated capture into the conditional
            // node's body graph, destroying the parent crashed in the driver
            // (A100, driver 595). Leaking it on this error path is harmless.
            detail::currentStream() = nullptr;
            cudaGraph_t g = nullptr;
            if (cudaStreamEndCapture(stream, &g) == cudaSuccess) cudaGraphDestroy(graph);
            (void)cudaGetLastError();
            throw;
        }
        detail::currentStream() = nullptr;
        cudaGraph_t captured = nullptr;
        if (cudaStreamEndCapture(stream, &captured) != cudaSuccess)
            return fail(nullptr, "end capture");  // see the catch above
        if (cudaGraphInstantiate(&exec_, graph, 0) != cudaSuccess) {
            exec_ = nullptr;
            return fail(graph, "instantiate");
        }
        cudaGraphDestroy(graph);
        return true;
    }
    static bool fail(cudaGraph_t graph, const char* step) {
        const cudaError_t e = cudaGetLastError();
        if (graph) cudaGraphDestroy(graph);
        // Said once under VELA_PROFILE: loops then replay one graph per iteration.
        static thread_local bool told = false;
        if (!told && std::getenv("VELA_PROFILE")) {
            told = true;
            std::fprintf(stderr, "DeviceLoop: conditional graph refused at %s (%s)\n", step, cudaGetErrorString(e));
        }
        return false;
    }
#endif
};

}  // namespace vela
