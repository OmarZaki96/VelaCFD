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

#include "vela/core/config.hpp"

#if defined(VELA_ENABLE_CUDA) && !defined(__CUDACC__)
#error "Files that launch kernels must be compiled as CUDA: add them with vela_cuda_sources() in CMake."
#endif

#if defined(VELA_ENABLE_CUDA)
#include <cuda_runtime.h>

#include "vela/core/cuda_check.hpp"
#endif

namespace vela {

#if defined(VELA_ENABLE_CUDA)
namespace detail {
template <class F>
__global__ void parallelForKernel(label n, F f) {
    const label stride = static_cast<label>(blockDim.x * gridDim.x);
    for (label i = static_cast<label>(blockIdx.x * blockDim.x + threadIdx.x); i < n; i += stride) {
        f(i);
    }
}
inline constexpr int blockSize = 256;
// Reductions use at most this many blocks; each writes one partial result,
// which the host combines in block order (deterministic for a fixed n).
inline constexpr int maxReduceBlocks = 1024;

// Device buffer for the partial results and pinned host buffer for their
// copy, allocated once per process (enough for 16-byte values).
inline void* reduceDeviceBuffer() {
    static void* p = [] {
        void* q = nullptr;
        VELA_CUDA_CHECK(cudaMalloc(&q, maxReduceBlocks * 16));
        return q;
    }();
    return p;
}
inline void* reduceHostBuffer() {
    static void* p = [] {
        void* q = nullptr;
        VELA_CUDA_CHECK(cudaMallocHost(&q, maxReduceBlocks * 16));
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
T reduce(label n, F f, Op op, T init) {
    static_assert(sizeof(T) <= 16, "reduction value type too large");
    const long long blocks = (static_cast<long long>(n) + blockSize - 1) / blockSize;
    const int grid = static_cast<int>(blocks < maxReduceBlocks ? blocks : maxReduceBlocks);
    T* dev = static_cast<T*>(reduceDeviceBuffer());
    T* host = static_cast<T*>(reduceHostBuffer());
    reduceKernel<T><<<grid, blockSize>>>(n, f, op, init, dev);
    VELA_CUDA_CHECK(cudaGetLastError());
    VELA_CUDA_CHECK(cudaMemcpy(host, dev, sizeof(T) * static_cast<std::size_t>(grid), cudaMemcpyDeviceToHost));
    T r = init;
    for (int b = 0; b < grid; ++b) r = op(r, host[b]);
    return r;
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

template <class F>
void parallel_for(label n, F f) {
    if (n <= 0) return;
#if defined(VELA_ENABLE_CUDA)
    // Cap the grid; the grid-stride loop covers the rest. 65535*256 threads is
    // far more than enough to saturate any current GPU.
    const long long blocks = (static_cast<long long>(n) + detail::blockSize - 1) / detail::blockSize;
    const unsigned grid = static_cast<unsigned>(blocks < 65535 ? blocks : 65535);
    detail::parallelForKernel<<<grid, detail::blockSize>>>(n, f);
    VELA_CUDA_CHECK(cudaGetLastError());
#else
#pragma omp parallel for schedule(static)
    for (label i = 0; i < n; ++i) f(i);
#endif
}

// Sum of f(i) for i in [0, n). Deterministic for a fixed backend and n.
template <class T, class F>
T parallel_sum(label n, F f) {
    if (n <= 0) return T(0);
#if defined(VELA_ENABLE_CUDA)
    return detail::reduce<T>(n, f, detail::SumOp{}, T(0));
#else
    T sum = T(0);
#pragma omp parallel for reduction(+ : sum) schedule(static)
    for (label i = 0; i < n; ++i) sum += f(i);
    return sum;
#endif
}

// Max of f(i) for i in [0, n); returns `init` for empty ranges.
template <class T, class F>
T parallel_max(label n, F f, T init) {
    if (n <= 0) return init;
#if defined(VELA_ENABLE_CUDA)
    return detail::reduce<T>(n, f, detail::MaxOp{}, init);
#else
    T m = init;
#pragma omp parallel for reduction(max : m) schedule(static)
    for (label i = 0; i < n; ++i) {
        const T v = f(i);
        m = v > m ? v : m;
    }
    return m;
#endif
}

}  // namespace vela
