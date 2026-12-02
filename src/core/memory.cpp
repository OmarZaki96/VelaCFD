// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/memory.hpp"

#include <chrono>
#include <cstdlib>
#include <cstring>
#include <new>
#include <type_traits>

#if defined(VELA_ENABLE_CUDA)
#include "vela/core/cuda_check.hpp"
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
}  // namespace
#endif

TransferCounters& transferCounters() {
    static TransferCounters c;
    return c;
}

namespace {
void* allocateImpl(std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    void* p = nullptr;
    if (usePool()) {
        VELA_CUDA_CHECK(cudaMallocAsync(&p, bytes, cudaStreamLegacy));
    } else {
        VELA_CUDA_CHECK(cudaMalloc(&p, bytes));
    }
    return p;
#else
    // 256-byte alignment matches cudaMalloc and keeps vector loads aligned.
    const std::size_t rounded = (bytes + 255) / 256 * 256;
    void* p = std::aligned_alloc(256, rounded);
    if (!p) throw std::bad_alloc();
    return p;
#endif
}

void deallocateImpl(void* ptr) noexcept {
#if defined(VELA_ENABLE_CUDA)
    if (usePool()) {
        cudaFreeAsync(ptr, cudaStreamLegacy);
    } else {
        cudaFree(ptr);
    }
#else
    std::free(ptr);
#endif
}

// Under VELA_PROFILE=2, runs f, waits for the device and records the time.
template <class F>
auto timed(const char* name, F f) {
    if (!prof::kernelTiming()) return f();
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
    ++transferCounters().hostToDevice;
    transferCounters().hostToDeviceBytes += static_cast<long long>(bytes);
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyHostToDevice", [&] { VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice)); });
#else
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToHost(void* dst, const void* src, std::size_t bytes) {
    ++transferCounters().deviceToHost;
    transferCounters().deviceToHostBytes += static_cast<long long>(bytes);
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyDeviceToHost", [&] { VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost)); });
#else
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToBackend(void* dst, const void* src, std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyDeviceToDevice", [&] { VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToDevice)); });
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
