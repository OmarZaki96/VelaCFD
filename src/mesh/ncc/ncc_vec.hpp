// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Double-precision host vector algebra of the non-conformal couple geometry
// (OpenFOAM 13 stitching). The operations evaluate in OpenFOAM's order
// (dot, cross, determinant, tensor rows) so that the intersections agree
// with OpenFOAM 13 to the last bit on the same input.
#pragma once

#include <array>
#include <cmath>
#include <limits>

namespace vela::ncc {

// OpenFOAM 13's double constants: small = epsilon, great = 1/small,
// vSmall = the smallest normal number, vGreat = max/10.
constexpr double kSmall = std::numeric_limits<double>::epsilon();
constexpr double kGreat = 1.0 / kSmall;
constexpr double kVSmall = std::numeric_limits<double>::min();
constexpr double kVGreat = std::numeric_limits<double>::max() / 10;
inline const double kRootVGreat = std::sqrt(kVGreat);

struct D3 {
    double x = 0, y = 0, z = 0;
    double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; }
    double& operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
};

// OpenFOAM max/min: (a > b) ? a : b.
inline double mx(double a, double b) { return a > b ? a : b; }
inline double mn(double a, double b) { return a < b ? a : b; }

inline D3 operator+(const D3& a, const D3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline D3 operator-(const D3& a, const D3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline D3 operator-(const D3& a) { return {-a.x, -a.y, -a.z}; }
inline D3 operator*(double s, const D3& a) { return {s * a.x, s * a.y, s * a.z}; }
inline D3 operator*(const D3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline D3 operator/(const D3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
inline D3& operator+=(D3& a, const D3& b) { return a = a + b; }
inline D3& operator-=(D3& a, const D3& b) { return a = a - b; }
inline double dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline D3 cross(const D3& a, const D3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double magSqr(const D3& a) { return dot(a, a); }
inline double mag(const D3& a) { return std::sqrt(magSqr(a)); }
inline D3 cmptMag(const D3& a) { return {std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)}; }
inline double cmptSum(const D3& a) { return a.x + a.y + a.z; }
inline double cmptMax(const D3& a) { return mx(mx(a.x, a.y), a.z); }
inline double cmptMin(const D3& a) { return mn(mn(a.x, a.y), a.z); }
inline double sgn(double a) { return a >= 0 ? 1.0 : -1.0; }  // OpenFOAM sign(): sign(0) = 1

// A 3x3 tensor by rows.
struct T3 {
    D3 x, y, z;
};
inline double det(const T3& t) {
    return t.x.x * t.y.y * t.z.z + t.x.y * t.y.z * t.z.x + t.x.z * t.y.x * t.z.y - t.x.x * t.y.z * t.z.y -
           t.x.y * t.y.x * t.z.z - t.x.z * t.y.y * t.z.x;
}
inline D3 dot(const T3& t, const D3& v) { return {dot(t.x, v), dot(t.y, v), dot(t.z, v)}; }

// a/b, or sign(a) sign(b) vGreat where that would overflow.
inline double protectedDivide(double a, double b) {
    return std::fabs(a) / kVGreat < std::fabs(b) ? a / b : sgn(a) * sgn(b) * kVGreat;
}
// a/b clipped to [0, 1] without overflow.
inline double protectedDivideAndClip01(double a, double b) {
    const double bStar = mx(std::fabs(a), std::fabs(b));
    return bStar == 0 ? 0 : mx(a * sgn(b), 0.0) / bStar;
}

// Index of the first smallest/largest of three (OpenFOAM findMin/findMax).
inline int findMin3(const std::array<double, 3>& v) {
    int i = 0;
    for (int j = 1; j < 3; ++j)
        if (v[j] < v[i]) i = j;
    return i;
}
inline int findMax3(const std::array<double, 3>& v) {
    int i = 0;
    for (int j = 1; j < 3; ++j)
        if (v[j] > v[i]) i = j;
    return i;
}

// Unit normal of a triangle (zero for a collapsed one).
inline D3 triNormal(const D3& a, const D3& b, const D3& c) {
    const D3 s = 0.5 * cross(b - a, c - a);
    const double m = mag(s);
    return m > 0 ? s / m : D3{};
}

}  // namespace vela::ncc
