// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// The few operating-system calls VelaCFD makes, for POSIX systems and for
// Windows (MinGW-w64 and MSVC builds, docs/install.md).

#include <cstdlib>
#include <ctime>
#include <string>

#if defined(_WIN32)
#include <malloc.h>
#else
#include <unistd.h>
#endif

namespace vela::platform {

// setenv(name, value, overwrite) / unsetenv(name).
inline void setEnv(const char* name, const char* value, bool overwrite) {
#if defined(_WIN32)
    if (!overwrite && std::getenv(name)) return;
    _putenv_s(name, value);
#else
    ::setenv(name, value, overwrite ? 1 : 0);
#endif
}

inline void unsetEnv(const char* name) {
#if defined(_WIN32)
    _putenv_s(name, "");
#else
    ::unsetenv(name);
#endif
}

// True when running as root (POSIX). Windows has no such user id: false.
inline bool runningAsRoot() {
#if defined(_WIN32)
    return false;
#else
    return ::geteuid() == 0;
#endif
}

// The machine's host name, or "" when it can't be read.
inline std::string hostName() {
#if defined(_WIN32)
    const char* h = std::getenv("COMPUTERNAME");
    return h ? h : "";
#else
    char buf[256] = {};
    if (gethostname(buf, sizeof buf - 1) != 0) return "";
    return buf;
#endif
}

// Local time of t (thread-safe localtime).
inline std::tm localTime(std::time_t t) {
    std::tm tm{};
#if defined(_WIN32)
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    return tm;
}

// Aligned host memory; release with alignedFree (Windows needs its own free).
inline void* alignedAlloc(std::size_t alignment, std::size_t size) {
#if defined(_WIN32)
    return _aligned_malloc(size, alignment);
#else
    return std::aligned_alloc(alignment, size);
#endif
}

inline void alignedFree(void* p) {
#if defined(_WIN32)
    _aligned_free(p);
#else
    std::free(p);
#endif
}

}  // namespace vela::platform
