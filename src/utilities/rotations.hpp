// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Rotation tensors as OpenFOAM v1912's transformPoints and
// surfaceTransformPoints build them (row-major 3x3).
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace vela::utilities::rotations {

constexpr double kPi = 3.14159265358979323846;

using V3 = std::array<double, 3>;
using T33 = std::array<double, 9>;  // row-major

inline V3 unit(V3 a) {
    const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    if (m == 0) throw std::runtime_error("zero-length rotation vector");
    return {a[0] / m, a[1] / m, a[2] / m};
}

inline T33 mul(const T33& a, const T33& b) {
    T33 c{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) c[3 * i + j] += a[3 * i + k] * b[3 * k + j];
    return c;
}

inline T33 rotX(double deg) {
    const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
    return {1, 0, 0, 0, c, -s, 0, s, c};
}
inline T33 rotY(double deg) {
    const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
    return {c, 0, s, 0, 1, 0, -s, 0, c};
}
inline T33 rotZ(double deg) {
    const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
    return {c, -s, 0, s, c, 0, 0, 0, 1};
}

// Rotation of `deg` degrees about `axis`, through its quaternion.
inline T33 axisAngle(V3 axis, double deg) {
    const V3 n = unit(axis);
    const double h = 0.5 * deg * kPi / 180;
    const double w = std::cos(h), x = std::sin(h) * n[0], y = std::sin(h) * n[1], z = std::sin(h) * n[2];
    return {w * w + x * x - y * y - z * z, 2 * (x * y - w * z),           2 * (x * z + w * y),
            2 * (x * y + w * z),           w * w - x * x + y * y - z * z, 2 * (y * z - w * x),
            2 * (x * z - w * y),           2 * (y * z + w * x),           w * w - x * x - y * y + z * z};
}

// Rotation turning direction a onto direction b, evaluated as OpenFOAM's
// rotationTensor (transform.H) does, operation by operation, after
// vector::normalise (each component divided by the magnitude):
// s I + (1 - s) n3 n3 / |n3|^2 + (b a - a b) with s = a.b, n3 = a x b;
// I + 2 a b when a and b are opposite; I when they are the same.
inline T33 rotationTensor(V3 a, V3 b) {
    auto norm = [](V3 v) {
        const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (m == 0) throw std::runtime_error("zero-length rotation vector");
        return V3{v[0] / m, v[1] / m, v[2] / m};
    };
    a = norm(a);
    b = norm(b);
    const double s = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    const V3 n3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    const double m3 = n3[0] * n3[0] + n3[1] * n3[1] + n3[2] * n3[2];
    T33 r{};
    if (m3 > 1e-15) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double d = i == j ? s : 0.0;
                const double q = ((1 - s) * (n3[i] * n3[j])) / m3;
                const double c = b[i] * a[j] - a[i] * b[j];
                r[3 * i + j] = (d + q) + c;
            }
    } else if (s < 0) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r[3 * i + j] = (i == j ? 1.0 : 0.0) + (2 * a[i]) * b[j];
    } else {
        r = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    }
    return r;
}

// R p for every point.
inline V3 apply(const T33& r, const V3& p) {
    return {r[0] * p[0] + r[1] * p[1] + r[2] * p[2], r[3] * p[0] + r[4] * p[1] + r[5] * p[2],
            r[6] * p[0] + r[7] * p[1] + r[8] * p[2]};
}

// OpenFOAM v2412 (coordinateRotations): axisAngle::rotation(axis, degrees)
// = identity for |angle| < VSMALL or |axis| < SMALL, else
// quaternion(normalised axis, deg*M_PI/180.0).R(), term by term.
inline T33 axisAngle2412(V3 axis, double deg) {
    const double am = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    if (std::abs(deg) < 1e-300 || am < 1e-15) return {1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double th = deg * M_PI / 180.0;
    const double w = std::cos(0.5 * th), sh = std::sin(0.5 * th);
    const V3 d{axis[0] / am, axis[1] / am, axis[2] / am};
    const double x = sh * d[0], y = sh * d[1], z = sh * d[2];
    const double w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
    const double txy = 2 * x * y, twz = 2 * w * z, txz = 2 * x * z, twy = 2 * w * y, tyz = 2 * y * z, twx = 2 * w * x;
    return {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
            tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
}

// v2412 euler::rotation in degrees: order XYZ (rollPitchYaw) or ZYX
// (yawPitchRoll), angles multiplied by degToRad() = M_PI/180.0.
inline T33 euler2412(V3 a, bool xyz) {
    constexpr double kDeg = M_PI / 180.0;
    const double a1 = a[0] * kDeg, a2 = a[1] * kDeg, a3 = a[2] * kDeg;
    const double c1 = std::cos(a1), s1 = std::sin(a1), c2 = std::cos(a2), s2 = std::sin(a2), c3 = std::cos(a3),
                 s3 = std::sin(a3);
    if (xyz)
        return {c2 * c3,
                -c2 * s3,
                s2,
                c1 * s3 + c3 * s1 * s2,
                c1 * c3 - s1 * s2 * s3,
                -c2 * s1,
                s1 * s3 - c1 * c3 * s2,
                c3 * s1 + c1 * s2 * s3,
                c1 * c2};
    return {c1 * c2,
            c1 * s2 * s3 - c3 * s1,
            s1 * s3 + c1 * c3 * s2,
            c2 * s1,
            c1 * c3 + s1 * s2 * s3,
            c3 * s1 * s2 - c1 * s3,
            -s2,
            c2 * s3,
            c2 * c3};
}

// v2412 -cylToCart '((origin) (axis) (direction))': axis and direction
// normalised (Vector::normalise), then coordinateRotations::axes(axis,
// direction) in E3_E1 order (columns: direction less its axis part,
// normalised; axis ^ that; axis normalised again); a point (r, theta
// [radians], z) goes to R (r cos theta, r sin theta, z) + origin.
struct CylToCart2412 {
    T33 R{};
    V3 origin{};
    explicit CylToCart2412(const std::array<double, 9>& v) {
        auto norm = [](V3 a) {
            const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
            if (m < 1e-150) return V3{0, 0, 0};
            return V3{a[0] / m, a[1] / m, a[2] / m};
        };
        origin = {v[0], v[1], v[2]};
        const V3 a1 = norm({v[3], v[4], v[5]});
        const double m1 = std::sqrt(a1[0] * a1[0] + a1[1] * a1[1] + a1[2] * a1[2]);
        if (m1 < 1e-150) throw std::runtime_error("-cylToCart: zero-length axis");
        const V3 ax1{a1[0] / m1, a1[1] / m1, a1[2] / m1};
        V3 ax2 = norm({v[6], v[7], v[8]});
        const double d = ax2[0] * ax1[0] + ax2[1] * ax1[1] + ax2[2] * ax1[2];
        for (std::size_t k = 0; k < 3; ++k) ax2[k] -= d * ax1[k];
        const double m2 = std::sqrt(ax2[0] * ax2[0] + ax2[1] * ax2[1] + ax2[2] * ax2[2]);
        if (m2 < 1e-15) throw std::runtime_error("-cylToCart: axis and direction are co-linear");
        for (std::size_t k = 0; k < 3; ++k) ax2[k] /= m2;
        const V3 ax3{ax1[1] * ax2[2] - ax1[2] * ax2[1], ax1[2] * ax2[0] - ax1[0] * ax2[2],
                     ax1[0] * ax2[1] - ax1[1] * ax2[0]};
        R = {ax2[0], ax3[0], ax1[0], ax2[1], ax3[1], ax1[1], ax2[2], ax3[2], ax1[2]};
    }
    V3 operator()(const V3& p) const {
        const double l0 = p[0] * std::cos(p[1]), l1 = p[0] * std::sin(p[1]), l2 = p[2];
        V3 q;
        for (std::size_t k = 0; k < 3; ++k) q[k] = (R[3 * k] * l0 + R[3 * k + 1] * l1 + R[3 * k + 2] * l2) + origin[k];
        return q;
    }
};

}  // namespace vela::utilities::rotations
