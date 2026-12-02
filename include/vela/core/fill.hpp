// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include "vela/core/memory.hpp"

namespace vela {

// Resizes `a` to n entries and sets them all to `value` on the backend (a
// kernel, no host-to-device copy). Callable from host-only sources.
// Instantiated for label, scalar, Vec3 and Tensor.
template <class T>
void fillArray(Array<T>& a, label n, const T& value);

}  // namespace vela
