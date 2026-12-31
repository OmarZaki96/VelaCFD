// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// The meshWave wall point, shared by the host wave (wall_functions.cpp) and
// the device wave (wall_distance_device.cpp) so both run the same
// arithmetic.
#include <cmath>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::models::detail {

// OpenFOAM SMALL and GREAT for the scalar type.
constexpr scalar kSmall = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
constexpr scalar kGreat = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);

// OpenFOAM wallPointData: nearest wall-face centre found so far, the
// squared distance to it, and the data of that wall face (its unit normal,
// as wallDist n, and a scalar, as wallPointYPlus's y*).
struct WallPoint {
    Vec3 origin{0, 0, 0};
    scalar distSqr = -kGreat;
    Vec3 normal{0, 0, 0};
    scalar data = 0;
    VELA_HD bool valid() const { return distSqr > -kSmall; }
    // wallPoint::update with FaceCellWave's propagation tolerance; with a
    // y+ cut-off (wallPointYPlus), points further than cutOff times the
    // wall's y* are not taken over.
    // With a direction (v2412 directionalMeshWave, directionalWallPointData)
    // the candidates are compared by their distance with the component along
    // it removed, the current one recomputed from its origin; the full
    // distance is stored.
    VELA_HD bool update(const Vec3& pt, const WallPoint& w2, scalar yPlusCutOff, const Vec3* dirn = nullptr) {
        const scalar tol = scalar(0.01);
        auto inPlane = [dirn](Vec3 d) { return dirn ? d - *dirn * dot(d, *dirn) : d; };
        const scalar dist2 = magSqr(inPlane(pt - w2.origin));
        if (valid()) {
            const scalar diff = (dirn ? magSqr(inPlane(pt - origin)) : distSqr) - dist2;
            if (diff < 0) return false;
            if (diff < kSmall || (distSqr > kSmall && diff / distSqr < tol)) return false;
        }
        if (yPlusCutOff > 0 && !(std::sqrt(dist2) / w2.data < yPlusCutOff)) return false;
        distSqr = dirn ? magSqr(pt - w2.origin) : dist2;
        origin = w2.origin;
        normal = w2.normal;
        data = w2.data;
        return true;
    }
    VELA_HD bool sameOrigin(const WallPoint& o) const {
        return valid() == o.valid() && origin.x == o.origin.x && origin.y == o.origin.y && origin.z == o.origin.z;
    }
};

}  // namespace vela::models::detail
