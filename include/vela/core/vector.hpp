// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <cmath>

#include "vela/core/config.hpp"

namespace vela {

// Small fixed-size 3-vector usable on host and device.
//
// Stored as an array of structs (x,y,z contiguous). A warp reading 32
// consecutive Vec3 values touches one contiguous 768-byte span, so loads stay
// coalesced; if profiling later shows a benefit, the Field layer can switch to
// separate x/y/z arrays without changing kernel code that uses Vec3 values.
struct Vec3 {
    scalar x{0}, y{0}, z{0};

    VELA_HD constexpr Vec3() = default;
    VELA_HD constexpr Vec3(scalar a, scalar b, scalar c) : x(a), y(b), z(c) {}

    VELA_HD Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    VELA_HD Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    VELA_HD Vec3& operator*=(scalar s) { x *= s; y *= s; z *= s; return *this; }
    VELA_HD Vec3& operator/=(scalar s) { x /= s; y /= s; z /= s; return *this; }
};

VELA_HD inline Vec3 operator+(Vec3 a, const Vec3& b) { return a += b; }
VELA_HD inline Vec3 operator-(Vec3 a, const Vec3& b) { return a -= b; }
VELA_HD inline Vec3 operator-(const Vec3& a) { return {-a.x, -a.y, -a.z}; }
VELA_HD inline Vec3 operator*(Vec3 a, scalar s) { return a *= s; }
VELA_HD inline Vec3 operator*(scalar s, Vec3 a) { return a *= s; }
VELA_HD inline Vec3 operator/(Vec3 a, scalar s) { return a /= s; }

VELA_HD inline scalar dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
VELA_HD inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
VELA_HD inline scalar magSqr(const Vec3& a) { return dot(a, a); }
VELA_HD inline scalar mag(const Vec3& a) { return std::sqrt(magSqr(a)); }

}  // namespace vela
