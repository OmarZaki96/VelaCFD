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

// smoothSolver works on colour-ordered copies of its vectors (entry p is
// cell Coloring::cells[p]) from this many cells on (VELA_GS_PERMUTE_CELLS,
// 0 disables); below, the extra copies cost more than coalescing saves.
inline label envCells(const char* name, label dflt) {
    const char* e = std::getenv(name);
    return e ? static_cast<label>(std::atol(e)) : dflt;
}
inline bool colourOrderedSmoother(label nCells) {
    static const label t = envCells("VELA_GS_PERMUTE_CELLS", 65536);
    return t > 0 && nCells >= t;
}

// 1e-300 is 0 in single precision, which would turn every breakdown guard
// below into a test against 0; float builds use 1e-37 (OpenFOAM's VSMALL).
#ifdef VELA_SINGLE_PRECISION
constexpr scalar vSmall = 1e-37f;
#else
constexpr scalar vSmall = 1e-300;
#endif
constexpr scalar normSmall = 1e-20;

}  // namespace vela::linalg::detail
