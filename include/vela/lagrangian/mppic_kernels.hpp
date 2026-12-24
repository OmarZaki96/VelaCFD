// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Device helpers of the MPPIC models: the averaging methods' interpolation
// and gradient, and the per-parcel velocity correction OpenFOAM v2412
// applies inside each tracking step (KinematicParcel::calcUCorrection).
#pragma once

#include <cmath>

#include "vela/core/config.hpp"
#include "vela/core/tensor.hpp"
#include "vela/core/vector.hpp"
#include "vela/lagrangian/tracking.hpp"

namespace vela::lagrangian {

namespace mppic_detail {
constexpr scalar kSmall = scalar(1e-15);  // OpenFOAM SMALL
}

// AveragingMethod::interpolate: the cell value (basic), or the cell and
// point values weighted by the barycentric coordinates (dual).
template <class T>
VELA_HD inline T avgInterp(const T* cell, const T* dual, int dualM, label c, const label* t, const Bary& y) {
    if (!dualM) return cell[c];
    return ((y.a * cell[c] + y.b * dual[t[0]]) + y.c * dual[t[1]]) + y.d * dual[t[2]];
}

// Dual::interpolateGrad of a scalar: the gradient of the linear function
// through the tet's cell and point values.
VELA_HD inline Vec3 avgGrad(const scalar* cell, const scalar* dual, const Vec3* pts, const Vec3* cc, label c,
                            const label* t) {
    const Vec3 C = cc[c];
    const Vec3 a = pts[t[0]] - C, b = pts[t[1]] - C, e = pts[t[2]] - C;
    const Tensor T = inv(Tensor{a.x, a.y, a.z, b.x, b.y, b.z, e.x, e.y, e.z});
    // t = -T^T.x - T^T.y - T^T.z (minus the sum of T's columns)
    const Vec3 tv = (Vec3{-T.xx, -T.yx, -T.zx} - Vec3{T.xy, T.yy, T.zy}) - Vec3{T.xz, T.yz, T.zz};
    const scalar s0 = dual[t[0]], s1 = dual[t[1]], s2 = dual[t[2]];
    const Vec3 TS{T.xx * s0 + T.xy * s1 + T.xz * s2, T.yx * s0 + T.yy * s1 + T.yz * s2,
                  T.zx * s0 + T.zy * s1 + T.zz * s2};
    return TS + tv * cell[c];
}

VELA_HD inline scalar magSqrOF(const Vec3& v) { return dotOF(v, v); }
VELA_HD inline scalar minModS(scalar a, scalar b) { return (a < 0 ? -a : a) < (b < 0 ? -b : b) ? a : b; }

// The fields OpenFOAM v2412 caches at the start of a step (KinematicCloud::
// preEvolve: updateAverages, the damping and packing models' cacheFields)
// for the velocity corrections during the move. damping: 0 none, 1
// relaxation; packing: 0 none, 1 explicit, 2 implicit.
struct MppicCorrView {
    int damping = 0, packing = 0, dual = 1, limiting = 0;
    scalar limitE = 0;
    const scalar* tauC = nullptr;  // damping 1/tau (cells, points)
    const scalar* tauD = nullptr;
    const Vec3* uC = nullptr;  // mean parcel velocity
    const Vec3* uD = nullptr;
    const scalar* volC = nullptr;  // volume fraction
    const scalar* volD = nullptr;
    const scalar* strC = nullptr;  // explicit packing: particle stress
    const scalar* strD = nullptr;
    const Vec3* faceArea = nullptr;      // implicit packing: face area vectors,
    const scalar* phiCorrect = nullptr;  // corrected face fluxes and
    const Vec3* uCorrect = nullptr;      // their reconstruction
    VELA_HD bool on() const { return damping != 0 || packing != 0; }
};

// DampingModel::velocityCorrection + PackingModel::velocityCorrection of a
// parcel with velocity U and density rho at state s (tri: the tet's face
// points), over dt.
VELA_HD inline Vec3 mppicCorrection(const MppicCorrView& v, const TrackMeshView& m, const TrackState& s,
                                    const label* tri, const Vec3& U, scalar rho, scalar dt) {
    using mppic_detail::kSmall;
    Vec3 UC{0, 0, 0};
    const label c = s.cell;
    if (v.damping == 1) {
        // DampingModels::Relaxation: (u - U) x/(x + 2), x = dt/tau.
        const scalar x = dt * avgInterp(v.tauC, v.tauD, v.dual, c, tri, s.y);
        const Vec3 u = avgInterp(v.uC, v.uD, v.dual, c, tri, s.y);
        UC = (u - U) * x / (x + scalar(2));
    }
    if (v.packing == 1) {
        // PackingModels::Explicit (v2412: alpha + SMALL in the denominator).
        const scalar alpha = avgInterp(v.volC, v.volD, 1, c, tri, s.y);
        const Vec3 alphaGrad = avgGrad(v.volC, v.volD, m.points, m.cellCentres, c, tri);
        const Vec3 uMean = avgInterp(v.uC, v.uD, 1, c, tri, s.y);
        const Vec3 tauGrad = avgGrad(v.strC, v.strD, m.points, m.cellCentres, c, tri);
        const Vec3 uRel = U - uMean;
        Vec3 dU{0, 0, 0};
        if (dotOF(uRel, alphaGrad) > 0) dU = (-dt) * tauGrad / (rho * (alpha + kSmall));
        if (v.limiting == 0) {
            UC += dU;
        } else {
            Vec3 b = (-(scalar(1) + v.limitE)) * uRel;
            if (v.limiting == 1) {
                const scalar mr = std::sqrt(magSqrOF(uRel));
                b = b * std::sqrt(magSqrOF(U)) / (mr > kSmall ? mr : kSmall);
            }
            UC += Vec3{minModS(dU.x, b.x), minModS(dU.y, b.y), minModS(dU.z, b.z)};
        }
    } else if (v.packing == 2) {
        // PackingModels::Implicit: the cell's uCorrect, its normal component
        // blended towards the face flux with the distance from the centre.
        const Vec3 Uc = v.uCorrect[c];
        const label f = s.tetFace;
        Vec3 nHat = v.faceArea[f];
        const scalar nMag = std::sqrt(magSqrOF(nHat));
        nHat /= nMag;
        const scalar t = s.y.a;
        UC += Uc + (scalar(1) - t) * nHat * (v.phiCorrect[f] / nMag - dotOF(Uc, nHat));
    }
    return UC;
}

}  // namespace vela::lagrangian
