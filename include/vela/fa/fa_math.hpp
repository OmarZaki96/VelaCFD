// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Small double-precision vector/tensor helpers for the finite-area layer,
// written so each operation rounds the way OpenFOAM's VectorSpace
// operations do (component-wise, same operand order).
#pragma once

#include <array>
#include <cmath>

namespace vela::fa {

using P3 = std::array<double, 3>;
using T33 = std::array<double, 9>;  // row-major xx xy xz yx yy yz zx zy zz

inline P3 operator+(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline P3 operator-(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline P3 operator-(const P3& a) { return {-a[0], -a[1], -a[2]}; }
inline P3 operator*(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
inline P3 operator*(const P3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
inline P3 operator/(const P3& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
inline P3& operator+=(P3& a, const P3& b) { return a = a + b; }
inline P3& operator-=(P3& a, const P3& b) { return a = a - b; }
inline double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline P3 cross(const P3& a, const P3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline double magSqr(const P3& a) { return a[0] * a[0] + a[1] * a[1] + a[2] * a[2]; }
inline double mag(const P3& a) { return std::sqrt(magSqr(a)); }
inline double mag(double a) { return std::fabs(a); }
constexpr double kRootVSmall = 1.0e-150;
constexpr double kSmall = 1.0e-15;
constexpr double kVSmall = 1.0e-300;
// OpenFOAM normalised(): zero below ROOTVSMALL.
inline P3 normalised(const P3& a) {
    const double s = mag(a);
    return s < kRootVSmall ? P3{0, 0, 0} : a / s;
}
inline double signOf(double s) { return s >= 0 ? 1.0 : -1.0; }
inline double pos(double s) { return s > 0 ? 1.0 : 0.0; }
inline double pos0(double s) { return s >= 0 ? 1.0 : 0.0; }

// Tensor helpers.
inline T33 tensorRows(const P3& r0, const P3& r1, const P3& r2) {
    return {r0[0], r0[1], r0[2], r1[0], r1[1], r1[2], r2[0], r2[1], r2[2]};
}
inline T33 identity() { return {1, 0, 0, 0, 1, 0, 0, 0, 1}; }
inline T33 transposed(const T33& t) { return {t[0], t[3], t[6], t[1], t[4], t[7], t[2], t[5], t[8]}; }
inline P3 dotTV(const T33& t, const P3& v) {
    return {t[0] * v[0] + t[1] * v[1] + t[2] * v[2], t[3] * v[0] + t[4] * v[1] + t[5] * v[2],
            t[6] * v[0] + t[7] * v[1] + t[8] * v[2]};
}
// OpenFOAM transform(tt, v): tt & v for vectors, v itself for scalars.
inline P3 transform(const T33& t, const P3& v) { return dotTV(t, v); }
inline double transform(const T33&, double v) { return v; }
inline P3 cmptMultiply(const P3& a, const P3& b) { return {a[0] * b[0], a[1] * b[1], a[2] * b[2]}; }

// Generic helpers so templates can treat scalars and vectors alike.
template <class T>
T zeroValue();
template <>
inline double zeroValue<double>() {
    return 0.0;
}
template <>
inline P3 zeroValue<P3>() {
    return {0, 0, 0};
}
template <class T>
constexpr int nComponents();
template <>
constexpr int nComponents<double>() {
    return 1;
}
template <>
constexpr int nComponents<P3>() {
    return 3;
}
// Type(pTraits<Type>::one): 1, or (1 1 1).
template <class T>
T unitValue();
template <>
inline double unitValue<double>() {
    return 1.0;
}
template <>
inline P3 unitValue<P3>() {
    return {1.0, 1.0, 1.0};
}
inline double& component(double& v, int) { return v; }
inline double component(const double& v, int) { return v; }
inline double& component(P3& v, int d) { return v[static_cast<std::size_t>(d)]; }
inline double component(const P3& v, int d) { return v[static_cast<std::size_t>(d)]; }
inline double cmptMultiply(double a, double b) { return a * b; }
inline double cmptMag(double a) { return std::fabs(a); }
inline P3 cmptMag(const P3& a) { return {std::fabs(a[0]), std::fabs(a[1]), std::fabs(a[2])}; }
inline double cmptMin(double a) { return a; }
inline double cmptMin(const P3& a) {
    double m = a[0];
    m = a[1] < m ? a[1] : m;
    m = a[2] < m ? a[2] : m;
    return m;
}
// OpenFOAM cmptAv: ((x + y) + z)/3.
inline double cmptAv(double a) { return a; }
inline double cmptAv(const P3& a) { return (a[0] + a[1] + a[2]) / 3; }

}  // namespace vela::fa
