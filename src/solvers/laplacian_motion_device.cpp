// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "laplacian_motion_device.hpp"

#include "vela/core/exec.hpp"

namespace vela::solvers {

template <class T>
void inverseDistancePointValues(const Vec3* points, const Vec3* Cf, const Vec3* C, const label* off, const label* src,
                                label nInternalFaces, const T* cells, const T* bnd, label nPoints, T* out) {
    parallel_for(
        nPoints, VELA_LAMBDA(label p) {
            const label e0 = off[p], e1 = off[p + 1];
            if (e0 == e1) return;
            const Vec3 x = points[p];
            scalar s = 0;
            for (label e = e0; e < e1; ++e) {
                const label k = src[e];
                const Vec3 c = k >= 0 ? C[k] : Cf[-k - 1];
                s += scalar(1) / mag(x - c);
            }
            T v{};
            for (label e = e0; e < e1; ++e) {
                const label k = src[e];
                const Vec3 c = k >= 0 ? C[k] : Cf[-k - 1];
                const scalar w = scalar(1) / mag(x - c);
                v = v + (w / s) * (k >= 0 ? cells[k] : bnd[-k - 1 - nInternalFaces]);
            }
            out[p] = v;
        });
}

template void inverseDistancePointValues<scalar>(const Vec3*, const Vec3*, const Vec3*, const label*, const label*,
                                                 label, const scalar*, const scalar*, label, scalar*);
template void inverseDistancePointValues<Vec3>(const Vec3*, const Vec3*, const Vec3*, const label*, const label*, label,
                                               const Vec3*, const Vec3*, label, Vec3*);

}  // namespace vela::solvers
