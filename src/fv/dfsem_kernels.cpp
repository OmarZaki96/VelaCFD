// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Compiled for CUDA with --fmad=false: the eddy sums must match the host
// loop they replace bit for bit, and a fused multiply-add rounds once where
// the host rounds twice. The arithmetic below keeps the host's operation
// order (eddy::uDash, component by component).
#include "dfsem_kernels.hpp"

#include <cmath>

#include "vela/core/exec.hpp"

namespace vela::fv::dfsem {

namespace {

// The fluctuation of eddy e at point (px, py, pz); u = 0 outside its
// support.
VELA_HD inline void uDash(const EddyData& e, double px, double py, double pz, const double* n, bool closed, double* u) {
    // position(n) = position0 + n x
    const double cx = e.position0[0] + n[0] * e.x;
    const double cy = e.position0[1] + n[1] * e.x;
    const double cz = e.position0[2] + n[2] * e.x;
    const double rx = (px - cx) / e.sigma[0];
    const double ry = (py - cy) / e.sigma[1];
    const double rz = (pz - cz) / e.sigma[2];
    u[0] = u[1] = u[2] = 0;
    const double mr = std::sqrt(rx * rx + ry * ry + rz * rz);
    if (mr > 1 || (closed && mr == 1)) return;
    const double* R = e.Rpg;
    // rp = Rpg^T & r
    const double rpx = R[0] * rx + R[3] * ry + R[6] * rz;
    const double rpy = R[1] * rx + R[4] * ry + R[7] * rz;
    const double rpz = R[2] * rx + R[5] * ry + R[8] * rz;
    const double qx = e.sigma[0] * (1 - rpx * rpx);
    const double qy = e.sigma[1] * (1 - rpy * rpy);
    const double qz = e.sigma[2] * (1 - rpz * rpz);
    // ra = rp ^ alpha
    const double rax = rpy * e.alpha[2] - rpz * e.alpha[1];
    const double ray = rpz * e.alpha[0] - rpx * e.alpha[2];
    const double raz = rpx * e.alpha[1] - rpy * e.alpha[0];
    const double upx = qx * rax, upy = qy * ray, upz = qz * raz;
    // c1 (Rpg & up)
    u[0] = e.c1 * (R[0] * upx + R[1] * upy + R[2] * upz);
    u[1] = e.c1 * (R[3] * upx + R[4] * upy + R[5] * upz);
    u[2] = e.c1 * (R[6] * upx + R[7] * upy + R[8] * upz);
}

}  // namespace

void eddySums(label nFaces, const Array<double>& Cf, const double n[3], const Array<EddyData>& eddies,
              Array<double>& sum, bool closedSupport) {
    if (sum.size() != 3 * nFaces) sum.resize(3 * nFaces);
    if (nFaces == 0) return;
    const double* cf = Cf.data();
    const EddyData* ed = eddies.data();
    const label nEddy = eddies.size();
    const double n0 = n[0], n1 = n[1], n2 = n[2];
    const bool closed = closedSupport;
    double* out = sum.data();
    parallel_for(
        nFaces, VELA_LAMBDA(label i) {
            const double nn[3] = {n0, n1, n2};
            const double px = cf[3 * i], py = cf[3 * i + 1], pz = cf[3 * i + 2];
            double sx = 0, sy = 0, sz = 0;
            for (label k = 0; k < nEddy; ++k) {
                double u[3];
                uDash(ed[k], px, py, pz, nn, closed, u);
                sx = sx + u[0];
                sy = sy + u[1];
                sz = sz + u[2];
            }
            out[3 * i] = sx;
            out[3 * i + 1] = sy;
            out[3 * i + 2] = sz;
        });
}

}  // namespace vela::fv::dfsem
