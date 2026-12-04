// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// Internal helpers for linalg sources (not installed).
#pragma once

#include <cstdlib>

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"

namespace vela::linalg::detail {

template <class T>
inline void ensureSize(Array<T>& a, label n) {
    if (a.size() != n) a = Array<T>(n);
}

template <class T>
inline Span<const T> cspan(const Array<T>& a) {
    return a.cspan();
}

template <class T>
inline Span<const T> cspan(Span<T> s) {
    return Span<const T>(s.data(), s.size());
}

// Gauss-Seidel smoothing on colour-ordered copies of the vectors (entry p
// is cell Coloring::cells[p]) from this many cells on
// (VELA_GS_PERMUTE_CELLS, 0 disables); below, the extra copies cost more
// than the coalesced sweeps save.
inline bool colourOrdered(label nCells) {
    static const label t = [] {
        const char* e = std::getenv("VELA_GS_PERMUTE_CELLS");
        return e ? static_cast<label>(std::atol(e)) : label(65536);
    }();
    return t > 0 && nCells >= t;
}

constexpr scalar vSmall = 1e-300;
constexpr scalar normSmall = 1e-20;

}  // namespace vela::linalg::detail
