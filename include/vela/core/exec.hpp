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
#include <thrust/execution_policy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/transform_reduce.h>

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
    return thrust::transform_reduce(thrust::device, thrust::counting_iterator<label>(0),
                                    thrust::counting_iterator<label>(n), f, T(0), thrust::plus<T>());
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
    return thrust::transform_reduce(thrust::device, thrust::counting_iterator<label>(0),
                                    thrust::counting_iterator<label>(n), f, init, thrust::maximum<T>());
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
