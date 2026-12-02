// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#if defined(VELA_ENABLE_CUDA)
#include <cuda_runtime.h>

#include <stdexcept>
#include <string>

namespace vela::detail {
inline void cudaCheck(cudaError_t err, const char* expr, const char* file, int line) {
    if (err != cudaSuccess) {
        throw std::runtime_error(std::string("CUDA error '") + cudaGetErrorString(err) + "' in " + expr + " at " +
                                 file + ":" + std::to_string(line));
    }
}
}  // namespace vela::detail

#define VELA_CUDA_CHECK(expr) ::vela::detail::cudaCheck((expr), #expr, __FILE__, __LINE__)
#endif
