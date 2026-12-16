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

}  // namespace vela::utilities::rotations
