// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Rank-2 tensor and the per-type helpers that let fv operators be written
// once for scalar, Vec3 and Tensor fields.
//
// Gradient convention follows OpenFOAM: grad(U)_ij = d U_j / d x_i, so a
// directional derivative is d & grad(U) = d_i grad(U)_ij.

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela {

struct Tensor {
    scalar xx{0}, xy{0}, xz{0}, yx{0}, yy{0}, yz{0}, zx{0}, zy{0}, zz{0};

    VELA_HD constexpr Tensor() = default;
    VELA_HD constexpr Tensor(scalar a, scalar b, scalar c, scalar d, scalar e, scalar f, scalar g, scalar h, scalar i)
        : xx(a), xy(b), xz(c), yx(d), yy(e), yz(f), zx(g), zy(h), zz(i) {}

    VELA_HD scalar& operator[](int k) { return (&xx)[k]; }
    VELA_HD scalar operator[](int k) const { return (&xx)[k]; }

    VELA_HD Tensor& operator+=(const Tensor& o) {
        for (int k = 0; k < 9; ++k) (*this)[k] += o[k];
        return *this;
    }
    VELA_HD Tensor& operator-=(const Tensor& o) {
        for (int k = 0; k < 9; ++k) (*this)[k] -= o[k];
        return *this;
    }
    VELA_HD Tensor& operator*=(scalar s) {
        for (int k = 0; k < 9; ++k) (*this)[k] *= s;
        return *this;
    }
    VELA_HD Tensor& operator/=(scalar s) {
        for (int k = 0; k < 9; ++k) (&xx)[k] /= s;
        return *this;
    }
};

VELA_HD inline Tensor operator+(Tensor a, const Tensor& b) { return a += b; }
VELA_HD inline Tensor operator-(Tensor a, const Tensor& b) { return a -= b; }
VELA_HD inline Tensor operator-(Tensor a) { return a *= scalar(-1); }
VELA_HD inline Tensor operator*(Tensor a, scalar s) { return a *= s; }
VELA_HD inline Tensor operator*(scalar s, Tensor a) { return a *= s; }
VELA_HD inline Tensor operator/(Tensor a, scalar s) { return a /= s; }

// a (x) b
VELA_HD inline Tensor outer(const Vec3& a, const Vec3& b) {
    return {a.x * b.x, a.x * b.y, a.x * b.z, a.y * b.x, a.y * b.y, a.y * b.z, a.z * b.x, a.z * b.y, a.z * b.z};
}
// v & T  (v_i T_ij)
VELA_HD inline Vec3 dot(const Vec3& v, const Tensor& t) {
    return {v.x * t.xx + v.y * t.yx + v.z * t.zx, v.x * t.xy + v.y * t.yy + v.z * t.zy,
            v.x * t.xz + v.y * t.yz + v.z * t.zz};
}
// T & v  (T_ij v_j)
VELA_HD inline Vec3 dot(const Tensor& t, const Vec3& v) {
    return {t.xx * v.x + t.xy * v.y + t.xz * v.z, t.yx * v.x + t.yy * v.y + t.yz * v.z,
            t.zx * v.x + t.zy * v.y + t.zz * v.z};
}
VELA_HD inline Tensor transpose(const Tensor& t) { return {t.xx, t.yx, t.zx, t.xy, t.yy, t.zy, t.xz, t.yz, t.zz}; }
// Coordinate transform by the rotation tensor R (OpenFOAM transform()):
// scalars are invariant, vectors become R v, tensors R T R^T.
VELA_HD inline scalar transform(const Tensor&, scalar v) { return v; }
VELA_HD inline Vec3 transform(const Tensor& R, const Vec3& v) { return dot(R, v); }
VELA_HD inline Tensor transform(const Tensor& R, const Tensor& T) {
    Tensor RT, out;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += R[3 * i + k] * T[3 * k + j];
            RT[3 * i + j] = s;
        }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += RT[3 * i + k] * R[3 * j + k];
            out[3 * i + j] = s;
        }
    return out;
}
VELA_HD inline scalar tr(const Tensor& t) { return t.xx + t.yy + t.zz; }
VELA_HD inline scalar det(const Tensor& t) {
    return t.xx * t.yy * t.zz + t.xy * t.yz * t.zx + t.xz * t.yx * t.zy - t.xx * t.yz * t.zy - t.xy * t.yx * t.zz -
           t.xz * t.yy * t.zx;
}
// Inverse by the adjugate over the determinant (the operation order of
// OpenFOAM's inv, so that results agree to the last bit).
VELA_HD inline Tensor inv(const Tensor& t) {
    const scalar d = det(t);
    return Tensor{t.yy * t.zz - t.zy * t.yz, t.xz * t.zy - t.xy * t.zz, t.xy * t.yz - t.xz * t.yy,
                  t.zx * t.yz - t.yx * t.zz, t.xx * t.zz - t.xz * t.zx, t.yx * t.xz - t.xx * t.yz,
                  t.yx * t.zy - t.yy * t.zx, t.xy * t.zx - t.xx * t.zy, t.xx * t.yy - t.yx * t.xy} /
           d;
}
VELA_HD inline scalar magSqr(const Tensor& t) {
    scalar s = 0;
    for (int k = 0; k < 9; ++k) s += t[k] * t[k];
    return s;
}

// ------------------------------------------------------- type traits
template <class T>
struct FieldTraits;

template <>
struct FieldTraits<scalar> {
    static constexpr int nComponents = 1;
    using Grad = Vec3;
    VELA_HD static scalar cmpt(const scalar& v, int) { return v; }
    VELA_HD static void setCmpt(scalar& v, int, scalar s) { v = s; }
    VELA_HD static scalar uniform(scalar s) { return s; }
};

template <>
struct FieldTraits<Vec3> {
    static constexpr int nComponents = 3;
    using Grad = Tensor;
    VELA_HD static scalar cmpt(const Vec3& v, int d) { return d == 0 ? v.x : (d == 1 ? v.y : v.z); }
    VELA_HD static void setCmpt(Vec3& v, int d, scalar s) {
        if (d == 0)
            v.x = s;
        else if (d == 1)
            v.y = s;
        else
            v.z = s;
    }
    VELA_HD static Vec3 uniform(scalar s) { return {s, s, s}; }
};

template <>
struct FieldTraits<Tensor> {
    static constexpr int nComponents = 9;
    using Grad = void;
    VELA_HD static scalar cmpt(const Tensor& v, int d) { return v[d]; }
    VELA_HD static void setCmpt(Tensor& v, int d, scalar s) { v[d] = s; }
    VELA_HD static Tensor uniform(scalar s) { return {s, s, s, s, s, s, s, s, s}; }
};

template <class T>
using GradType = typename FieldTraits<T>::Grad;

// Sf (x) phi: Vec3 for scalar phi, Tensor for vector phi.
VELA_HD inline Vec3 outerProduct(const Vec3& a, scalar v) { return a * v; }
VELA_HD inline Tensor outerProduct(const Vec3& a, const Vec3& v) { return outer(a, v); }

// d & grad(phi): the change of phi along d.
VELA_HD inline scalar dotGrad(const Vec3& d, const Vec3& g) { return dot(d, g); }
VELA_HD inline Vec3 dotGrad(const Vec3& d, const Tensor& g) { return dot(d, g); }

// Component-wise product (OpenFOAM cmptMultiply).
VELA_HD inline scalar cmptMultiply(scalar a, scalar b) { return a * b; }
VELA_HD inline Vec3 cmptMultiply(const Vec3& a, const Vec3& b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
VELA_HD inline Tensor cmptMultiply(const Tensor& a, const Tensor& b) {
    Tensor r;
    for (int k = 0; k < 9; ++k) r[k] = a[k] * b[k];
    return r;
}

// Average of components (OpenFOAM cmptAv).
VELA_HD inline scalar cmptAv(scalar a) { return a; }
VELA_HD inline scalar cmptAv(const Vec3& a) { return (a.x + a.y + a.z) / 3; }
VELA_HD inline scalar cmptAv(const Tensor& a) {
    scalar s = 0;
    for (int k = 0; k < 9; ++k) s += a[k];
    return s / 9;
}

// Largest component magnitude (OpenFOAM cmptMax(cmptMag(.))).
VELA_HD inline scalar cmptMaxMag(scalar a) { return a < 0 ? -a : a; }
VELA_HD inline scalar cmptMaxMag(const Vec3& a) {
    const scalar x = a.x < 0 ? -a.x : a.x, y = a.y < 0 ? -a.y : a.y, z = a.z < 0 ? -a.z : a.z;
    return x > y ? (x > z ? x : z) : (y > z ? y : z);
}

// Smallest component (OpenFOAM cmptMin).
VELA_HD inline scalar cmptMin(scalar a) { return a; }
VELA_HD inline scalar cmptMin(const Vec3& a) { return a.x < a.y ? (a.x < a.z ? a.x : a.z) : (a.y < a.z ? a.y : a.z); }

VELA_HD inline scalar magSqrT(scalar a) { return a * a; }
VELA_HD inline scalar magSqrT(const Vec3& a) { return magSqr(a); }
VELA_HD inline scalar magSqrT(const Tensor& a) { return magSqr(a); }

}  // namespace vela
