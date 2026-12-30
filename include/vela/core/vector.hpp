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

// a * b rounded on its own, never fused into a multiply-add (nvcc contracts
// a * b + c by default; host builds do not). Use it where a sum of products
// cancels and its round-off then decides a branch, so that the device takes
// the host's (and OpenFOAM's) branch.
VELA_HD inline scalar mulRounded(scalar a, scalar b) {
#if defined(__CUDA_ARCH__)
    if constexpr (sizeof(scalar) == sizeof(double))
        return __dmul_rn(a, b);
    else
        return __fmul_rn(a, b);
#else
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    return a * b;
#endif
}
// dot(a, b) with each product rounded on its own, summed as dot() does.
VELA_HD inline scalar dotRounded(const Vec3& a, const Vec3& b) {
#if defined(__clang__) && !defined(__CUDA_ARCH__)
#pragma clang fp contract(off)
#endif
    return mulRounded(a.x, b.x) + mulRounded(a.y, b.y) + mulRounded(a.z, b.z);
}
VELA_HD inline scalar mag(const Vec3& a) { return std::sqrt(magSqr(a)); }

}  // namespace vela
