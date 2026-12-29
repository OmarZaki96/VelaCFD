// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Preloaded library for VELA_DEVICE_CHECK=1 (src/core/memory.cpp): operator new
// takes its memory from one region, which the check closes while a kernel runs,
// so a kernel that uses a host pointer (std::vector data, a member of an object
// on the heap) is reported. malloc is left alone: the OpenMP runtime uses it.

#include <sys/mman.h>

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>

namespace {
constexpr std::size_t kArena = std::size_t(1) << 36;  // address space only
constexpr std::size_t kChunk = 64 * 1024;
constexpr std::size_t kChunks = kArena / kChunk;
constexpr int kClasses = 12;  // 16 B ... 32 kB
struct Free {
    Free* next;
};
unsigned char* gBase = nullptr;
std::size_t gUsed = 0;  // bytes, whole chunks
Free* gFree[kClasses];  // small blocks
std::uint32_t* gLen;    // per chunk: chunks of a large block, or 0
std::uint8_t* gClass;   // per chunk: small class + 1
struct Big {            // free large blocks, first fit
    std::uint32_t at, len;
};
Big* gBig;
std::size_t gNBig = 0;
std::atomic_flag gLock = ATOMIC_FLAG_INIT;

struct Lock {
    Lock() {
        while (gLock.test_and_set(std::memory_order_acquire)) {
        }
    }
    ~Lock() { gLock.clear(std::memory_order_release); }
};
void* reserve(std::size_t n, int prot) {
    void* p = mmap(nullptr, n, prot, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (p == MAP_FAILED) std::abort();
    return p;
}
void init() {
    gBase = static_cast<unsigned char*>(reserve(kArena, PROT_READ | PROT_WRITE));
    madvise(gBase, kArena, MADV_HUGEPAGE);
    gLen = static_cast<std::uint32_t*>(reserve(kChunks * sizeof(std::uint32_t), PROT_READ | PROT_WRITE));
    gClass = static_cast<std::uint8_t*>(reserve(kChunks, PROT_READ | PROT_WRITE));
    gBig = static_cast<Big*>(reserve(kChunks * sizeof(Big), PROT_READ | PROT_WRITE));
}
void* chunks(std::size_t len) {
    for (std::size_t i = 0; i < gNBig; ++i) {
        if (gBig[i].len < len) continue;
        const std::size_t at = gBig[i].at;
        gBig[i].at += static_cast<std::uint32_t>(len);
        gBig[i].len -= static_cast<std::uint32_t>(len);
        if (gBig[i].len == 0) gBig[i] = gBig[--gNBig];
        return gBase + at * kChunk;
    }
    if (gUsed + len * kChunk > kArena) return nullptr;
    void* p = gBase + gUsed;
    gUsed += len * kChunk;
    return p;
}
void* take(std::size_t n) {
    Lock l;
    if (!gBase) init();
    int c = 0;
    while (c < kClasses && (std::size_t(16) << c) < n) ++c;
    if (c == kClasses) {
        const std::size_t len = (n + kChunk - 1) / kChunk;
        void* p = chunks(len);
        if (p) gLen[(static_cast<unsigned char*>(p) - gBase) / kChunk] = static_cast<std::uint32_t>(len);
        return p;
    }
    if (!gFree[c]) {
        auto* p = static_cast<unsigned char*>(chunks(1));
        if (!p) return nullptr;
        gClass[(p - gBase) / kChunk] = static_cast<std::uint8_t>(c + 1);
        const std::size_t s = std::size_t(16) << c;
        for (std::size_t o = kChunk; o >= s; o -= s) {
            auto* f = reinterpret_cast<Free*>(p + o - s);
            f->next = gFree[c];
            gFree[c] = f;
        }
    }
    Free* f = gFree[c];
    gFree[c] = f->next;
    return f;
}
void give(void* q) {
    if (!q) return;
    auto* p = static_cast<unsigned char*>(q);
    if (!gBase || p < gBase || p >= gBase + kArena) {
        std::free(q);
        return;
    }
    Lock l;
    const std::size_t k = static_cast<std::size_t>(p - gBase) / kChunk;
    if (gClass[k]) {
        auto* f = static_cast<Free*>(q);
        f->next = gFree[gClass[k] - 1];
        gFree[gClass[k] - 1] = f;
        return;
    }
    gBig[gNBig++] = {static_cast<std::uint32_t>(k), gLen[k]};
    gLen[k] = 0;
}
}  // namespace

extern "C" void vela_heap_guard_region(unsigned char** base, std::size_t* used) {
    *base = gBase;
    *used = gUsed;
}
void* operator new(std::size_t n) {
    void* p = take(n ? n : 1);
    if (!p) throw std::bad_alloc();
    return p;
}
void* operator new[](std::size_t n) { return operator new(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept { return take(n ? n : 1); }
void* operator new[](std::size_t n, const std::nothrow_t&) noexcept { return take(n ? n : 1); }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { give(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { give(p); }
