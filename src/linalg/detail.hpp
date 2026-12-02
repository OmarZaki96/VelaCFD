// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// Internal helpers for linalg sources (not installed).
#pragma once

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"

namespace vela::linalg::detail {

inline void ensureSize(Array<scalar>& a, label n) {
    if (a.size() != n) a = Array<scalar>(n);
}

template <class T>
inline Span<const T> cspan(const Array<T>& a) {
    return a.cspan();
}

template <class T>
inline Span<const T> cspan(Span<T> s) {
    return Span<const T>(s.data(), s.size());
}

constexpr scalar vSmall = 1e-300;
constexpr scalar normSmall = 1e-20;

}  // namespace vela::linalg::detail
