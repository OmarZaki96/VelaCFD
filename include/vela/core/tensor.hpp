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

    // Component k in row-major order. A switch, not (&xx)[k]: indexing past
    // a member is undefined, and clang -O2 then dropped stores made through
    // it (symmetryPlane on symmTensor fields came out wrong).
    VELA_HD scalar& operator[](int k) {
        switch (k) {
        case 0: return xx;
        case 1: return xy;
        case 2: return xz;
        case 3: return yx;
        case 4: return yy;
        case 5: return yz;
        case 6: return zx;
        case 7: return zy;
        default: return zz;
        }
    }
    VELA_HD scalar operator[](int k) const { return const_cast<Tensor&>(*this)[k]; }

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
        for (int k = 0; k < 9; ++k) (*this)[k] /= s;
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

// Symmetric rank-2 tensor (OpenFOAM symmTensor), stored xx xy xz yy yz zz.
// The products and norms below keep OpenFOAM's summation order, so
// symmTensor expressions round like OpenFOAM's.
struct SymmTensor {
    scalar xx{0}, xy{0}, xz{0}, yy{0}, yz{0}, zz{0};

    VELA_HD constexpr SymmTensor() = default;
    VELA_HD constexpr SymmTensor(scalar a, scalar b, scalar c, scalar d, scalar e, scalar f)
        : xx(a), xy(b), xz(c), yy(d), yz(e), zz(f) {}

    // Component k in the order xx xy xz yy yz zz (a switch: see Tensor).
    VELA_HD scalar& operator[](int k) {
        switch (k) {
        case 0: return xx;
        case 1: return xy;
        case 2: return xz;
        case 3: return yy;
        case 4: return yz;
        default: return zz;
        }
    }
    VELA_HD scalar operator[](int k) const { return const_cast<SymmTensor&>(*this)[k]; }

    VELA_HD SymmTensor& operator+=(const SymmTensor& o) {
        for (int k = 0; k < 6; ++k) (*this)[k] += o[k];
        return *this;
    }
    VELA_HD SymmTensor& operator-=(const SymmTensor& o) {
        for (int k = 0; k < 6; ++k) (*this)[k] -= o[k];
        return *this;
    }
    VELA_HD SymmTensor& operator*=(scalar s) {
        for (int k = 0; k < 6; ++k) (*this)[k] *= s;
        return *this;
    }
    VELA_HD SymmTensor& operator/=(scalar s) {
        for (int k = 0; k < 6; ++k) (*this)[k] /= s;
        return *this;
    }
};

VELA_HD inline SymmTensor operator+(SymmTensor a, const SymmTensor& b) { return a += b; }
VELA_HD inline SymmTensor operator-(SymmTensor a, const SymmTensor& b) { return a -= b; }
VELA_HD inline SymmTensor operator*(SymmTensor a, scalar s) { return a *= s; }
VELA_HD inline SymmTensor operator*(scalar s, SymmTensor a) {
    for (int k = 0; k < 6; ++k) a[k] = s * a[k];
    return a;
}
VELA_HD inline SymmTensor operator/(SymmTensor a, scalar s) { return a /= s; }

// v (x) v
VELA_HD inline SymmTensor sqr(const Vec3& v) {
    return {v.x * v.x, v.x * v.y, v.x * v.z, v.y * v.y, v.y * v.z, v.z * v.z};
}
// (T + T^T)/2
VELA_HD inline SymmTensor symm(const Tensor& t) {
    return {t.xx, scalar(0.5) * (t.xy + t.yx), scalar(0.5) * (t.xz + t.zx), t.yy, scalar(0.5) * (t.yz + t.zy), t.zz};
}
// Coordinate transform by the rotation tensor R: R S R^T.
VELA_HD inline SymmTensor transform(const Tensor& R, const SymmTensor& S) {
    const Tensor T = transform(R, Tensor{S.xx, S.xy, S.xz, S.xy, S.yy, S.yz, S.xz, S.yz, S.zz});
    return {T.xx, T.xy, T.xz, T.yy, T.yz, T.zz};
}
// v & S (OpenFOAM's summation order).
VELA_HD inline Vec3 dot(const Vec3& v, const SymmTensor& t) {
    return {v.x * t.xx + v.y * t.xy + v.z * t.xz, v.x * t.xy + v.y * t.yy + v.z * t.yz,
            v.x * t.xz + v.y * t.yz + v.z * t.zz};
}
VELA_HD inline scalar tr(const SymmTensor& t) { return t.xx + t.yy + t.zz; }
// t - tr(t) I/3
VELA_HD inline SymmTensor dev(const SymmTensor& t) {
    const scalar s = (scalar(1) / scalar(3)) * tr(t);
    return {t.xx - s, t.xy, t.xz, t.yy - s, t.yz, t.zz - s};
}
VELA_HD inline scalar magSqr(const SymmTensor& t) {
    return t.xx * t.xx + 2 * (t.xy * t.xy) + 2 * (t.xz * t.xz) + t.yy * t.yy + 2 * (t.yz * t.yz) + t.zz * t.zz;
}
// a && b
VELA_HD inline scalar ddot(const SymmTensor& a, const SymmTensor& b) {
    return a.xx * b.xx + 2 * a.xy * b.xy + 2 * a.xz * b.xz + a.yy * b.yy + 2 * a.yz * b.yz + a.zz * b.zz;
}
VELA_HD inline scalar ddot(const Tensor& a, const SymmTensor& b) {
    return a.xx * b.xx + a.xy * b.xy + a.xz * b.xz + a.yx * b.xy + a.yy * b.yy + a.yz * b.yz + a.zx * b.xz +
           a.zy * b.yz + a.zz * b.zz;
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

// Gradient of a symmTensor field, one vector per component (OpenFOAM
// treats symmTensor gradients component by component, e.g. in the
// non-orthogonal correction of a laplacian).
struct SymmTensorGrad {
    Vec3 c[6];

    VELA_HD SymmTensorGrad& operator+=(const SymmTensorGrad& o) {
        for (int k = 0; k < 6; ++k) c[k] += o.c[k];
        return *this;
    }
    VELA_HD SymmTensorGrad& operator-=(const SymmTensorGrad& o) {
        for (int k = 0; k < 6; ++k) c[k] -= o.c[k];
        return *this;
    }
    VELA_HD SymmTensorGrad& operator*=(scalar s) {
        for (int k = 0; k < 6; ++k) c[k] *= s;
        return *this;
    }
    VELA_HD SymmTensorGrad& operator/=(scalar s) {
        for (int k = 0; k < 6; ++k) c[k] /= s;
        return *this;
    }
};
VELA_HD inline SymmTensorGrad operator+(SymmTensorGrad a, const SymmTensorGrad& b) { return a += b; }
VELA_HD inline SymmTensorGrad operator-(SymmTensorGrad a, const SymmTensorGrad& b) { return a -= b; }
VELA_HD inline SymmTensorGrad operator*(SymmTensorGrad a, scalar s) { return a *= s; }
VELA_HD inline SymmTensorGrad operator*(scalar s, SymmTensorGrad a) {
    for (int k = 0; k < 6; ++k) a.c[k] = s * a.c[k];
    return a;
}
VELA_HD inline SymmTensorGrad operator/(SymmTensorGrad a, scalar s) { return a /= s; }
VELA_HD inline SymmTensor operator-(const SymmTensor& a) { return {-a.xx, -a.xy, -a.xz, -a.yy, -a.yz, -a.zz}; }

template <>
struct FieldTraits<SymmTensor> {
    static constexpr int nComponents = 6;
    using Grad = SymmTensorGrad;
    VELA_HD static scalar cmpt(const SymmTensor& v, int d) { return v[d]; }
    VELA_HD static void setCmpt(SymmTensor& v, int d, scalar s) { v[d] = s; }
    VELA_HD static SymmTensor uniform(scalar s) { return {s, s, s, s, s, s}; }
};

// G'_{p,ij} = R_pq R_ia R_jb G_{q,ab} (third-order transform).
VELA_HD inline SymmTensorGrad transform(const Tensor& R, const SymmTensorGrad& g) {
    // Gradient direction first (each component's gradient vector), then
    // the tensor indices (for each gradient direction).
    SymmTensorGrad a;
    for (int k = 0; k < 6; ++k) a.c[k] = dot(R, g.c[k]);
    SymmTensorGrad out;
    for (int p = 0; p < 3; ++p) {
        SymmTensor s;
        for (int k = 0; k < 6; ++k) s[k] = FieldTraits<Vec3>::cmpt(a.c[k], p);
        const SymmTensor r = transform(R, s);
        for (int k = 0; k < 6; ++k) FieldTraits<Vec3>::setCmpt(out.c[k], p, r[k]);
    }
    return out;
}

template <>
struct FieldTraits<SymmTensorGrad> {
    static constexpr int nComponents = 18;
    using Grad = void;
    VELA_HD static scalar cmpt(const SymmTensorGrad& v, int d) {
        return FieldTraits<Vec3>::cmpt(v.c[d / 3], d % 3);
    }
    VELA_HD static void setCmpt(SymmTensorGrad& v, int d, scalar s) { FieldTraits<Vec3>::setCmpt(v.c[d / 3], d % 3, s); }
    VELA_HD static SymmTensorGrad uniform(scalar s) {
        SymmTensorGrad g;
        for (int k = 0; k < 6; ++k) g.c[k] = {s, s, s};
        return g;
    }
};

template <class T>
using GradType = typename FieldTraits<T>::Grad;

// Sf (x) phi: Vec3 for scalar phi, Tensor for vector phi.
VELA_HD inline Vec3 outerProduct(const Vec3& a, scalar v) { return a * v; }
VELA_HD inline Tensor outerProduct(const Vec3& a, const Vec3& v) { return outer(a, v); }
VELA_HD inline SymmTensorGrad outerProduct(const Vec3& a, const SymmTensor& v) {
    SymmTensorGrad g;
    for (int k = 0; k < 6; ++k) g.c[k] = a * v[k];
    return g;
}

// d & grad(phi): the change of phi along d.
VELA_HD inline scalar dotGrad(const Vec3& d, const Vec3& g) { return dot(d, g); }
VELA_HD inline Vec3 dotGrad(const Vec3& d, const Tensor& g) { return dot(d, g); }
VELA_HD inline SymmTensor dotGrad(const Vec3& d, const SymmTensorGrad& g) {
    SymmTensor r;
    for (int k = 0; k < 6; ++k) r[k] = dot(d, g.c[k]);
    return r;
}

// Component-wise product (OpenFOAM cmptMultiply).
VELA_HD inline scalar cmptMultiply(scalar a, scalar b) { return a * b; }
VELA_HD inline Vec3 cmptMultiply(const Vec3& a, const Vec3& b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
VELA_HD inline Tensor cmptMultiply(const Tensor& a, const Tensor& b) {
    Tensor r;
    for (int k = 0; k < 9; ++k) r[k] = a[k] * b[k];
    return r;
}

VELA_HD inline SymmTensor cmptMultiply(const SymmTensor& a, const SymmTensor& b) {
    SymmTensor r;
    for (int k = 0; k < 6; ++k) r[k] = a[k] * b[k];
    return r;
}

VELA_HD inline SymmTensorGrad cmptMultiply(const SymmTensorGrad& a, const SymmTensorGrad& b) {
    SymmTensorGrad r;
    for (int k = 0; k < 6; ++k) r.c[k] = cmptMultiply(a.c[k], b.c[k]);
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

VELA_HD inline scalar cmptAv(const SymmTensor& a) {
    scalar s = 0;
    for (int k = 0; k < 6; ++k) s += a[k];
    return s / 6;
}

// Largest component magnitude (OpenFOAM cmptMax(cmptMag(.))).
VELA_HD inline scalar cmptMaxMag(scalar a) { return a < 0 ? -a : a; }
VELA_HD inline scalar cmptMaxMag(const Vec3& a) {
    const scalar x = a.x < 0 ? -a.x : a.x, y = a.y < 0 ? -a.y : a.y, z = a.z < 0 ? -a.z : a.z;
    return x > y ? (x > z ? x : z) : (y > z ? y : z);
}

VELA_HD inline scalar cmptMaxMag(const SymmTensor& a) {
    scalar m = 0;
    for (int k = 0; k < 6; ++k) {
        const scalar x = a[k] < 0 ? -a[k] : a[k];
        if (x > m) m = x;
    }
    return m;
}

// Smallest component (OpenFOAM cmptMin).
VELA_HD inline scalar cmptMin(scalar a) { return a; }
VELA_HD inline scalar cmptMin(const Vec3& a) { return a.x < a.y ? (a.x < a.z ? a.x : a.z) : (a.y < a.z ? a.y : a.z); }

VELA_HD inline scalar cmptMin(const SymmTensor& a) {
    scalar m = a[0];
    for (int k = 1; k < 6; ++k)
        if (a[k] < m) m = a[k];
    return m;
}

VELA_HD inline scalar magSqrT(scalar a) { return a * a; }
VELA_HD inline scalar magSqrT(const Vec3& a) { return magSqr(a); }
VELA_HD inline scalar magSqrT(const Tensor& a) { return magSqr(a); }
VELA_HD inline scalar magSqrT(const SymmTensor& a) { return magSqr(a); }

}  // namespace vela
