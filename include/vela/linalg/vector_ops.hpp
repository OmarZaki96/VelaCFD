// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"

// Level-1 vector kernels on backend memory. Each call is one kernel
// launch (plus one reduction where a scalar is returned).
namespace vela::linalg {

void fill(Span<scalar> x, scalar value);
void copy(Span<scalar> dst, Span<const scalar> src);
// y += a x
void axpy(Span<scalar> y, scalar a, Span<const scalar> x);
// y = x + b y
void xpby(Span<scalar> y, Span<const scalar> x, scalar b);
// y = a*x
void scale(Span<scalar> y, scalar a, Span<const scalar> x);

scalar dot(Span<const scalar> x, Span<const scalar> y);
scalar sumMag(Span<const scalar> x);
scalar sum(Span<const scalar> x);
scalar maxMag(Span<const scalar> x);

}  // namespace vela::linalg
