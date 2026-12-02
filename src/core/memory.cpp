// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/memory.hpp"

#include <cstdlib>
#include <cstring>
#include <new>

#if defined(VELA_ENABLE_CUDA)
#include "vela/core/cuda_check.hpp"
#endif

namespace vela::mem {

void* allocate(std::size_t bytes) {
    if (bytes == 0) return nullptr;
#if defined(VELA_ENABLE_CUDA)
    void* p = nullptr;
    VELA_CUDA_CHECK(cudaMalloc(&p, bytes));
    return p;
#else
    // 256-byte alignment matches cudaMalloc and keeps vector loads aligned.
    const std::size_t rounded = (bytes + 255) / 256 * 256;
    void* p = std::aligned_alloc(256, rounded);
    if (!p) throw std::bad_alloc();
    return p;
#endif
}

void deallocate(void* ptr) noexcept {
    if (!ptr) return;
#if defined(VELA_ENABLE_CUDA)
    cudaFree(ptr);
#else
    std::free(ptr);
#endif
}

void copyHostToBackend(void* dst, const void* src, std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
#else
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToHost(void* dst, const void* src, std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
#else
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToBackend(void* dst, const void* src, std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToDevice));
#else
    std::memcpy(dst, src, bytes);
#endif
}

void synchronize() {
#if defined(VELA_ENABLE_CUDA)
    VELA_CUDA_CHECK(cudaDeviceSynchronize());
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
