// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/ordered_wave.hpp"

#include <numeric>
#include <vector>

#if defined(VELA_ENABLE_CUDA)
#include <cub/device/device_scan.cuh>
#endif

namespace vela::wave {

label exclusiveScan(const label* in, label* out, label n) {
    if (n <= 0) return 0;
#if defined(VELA_ENABLE_CUDA)
    static thread_local Array<unsigned char> temp;
    if (!vela::detail::capturing()) vela::detail::flushDeferredLaunches();
    cudaStream_t st = vela::detail::currentStream();
    std::size_t bytes = 0;
    VELA_CUDA_CHECK(cub::DeviceScan::ExclusiveSum(nullptr, bytes, in, out, n, st));
    if (static_cast<std::size_t>(temp.size()) < bytes) temp.resize(static_cast<label>(bytes));
    VELA_CUDA_CHECK(cub::DeviceScan::ExclusiveSum(temp.data(), bytes, in, out, n, st));
    label last[2];
    VELA_CUDA_CHECK(cudaMemcpyAsync(&last[0], out + n - 1, sizeof(label), cudaMemcpyDeviceToHost, st));
    VELA_CUDA_CHECK(cudaMemcpyAsync(&last[1], in + n - 1, sizeof(label), cudaMemcpyDeviceToHost, st));
    VELA_CUDA_CHECK(cudaStreamSynchronize(st));
    return last[0] + last[1];
#else
    label s = 0;
    for (label i = 0; i < n; ++i) {
        const label v = in[i];
        out[i] = s;
        s += v;
    }
    return s;
#endif
}

}  // namespace vela::wave
