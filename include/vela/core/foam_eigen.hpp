// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Eigenvalues and eigenvectors of a general 3x3 tensor as OpenFOAM v1912
// computes them (eigenValues / eigenVector / eigenVectors of tensor): the
// characteristic cubic x^3 + b x^2 + c x + d is solved by its closed form
// (one root evaluated directly, the others from a linear and a quadratic
// equation), complex roots are taken as 0 and the three are sorted.
#pragma once

#include <cmath>

#include "vela/core/config.hpp"

namespace vela::foamEigen {

struct Root {
    int type;  // 0 real, 1 complex, 2 +inf, 3 -inf, 4 nan
    scalar x;
};

VELA_HD inline scalar signOf(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }

VELA_HD inline Root linearRoot(scalar a, scalar b) {
    if (a == 0) return {4, 0};
    if (fabs(b / scalar(1e300)) >= fabs(a)) return {signOf(a) == signOf(b) ? 3 : 2, 0};
    return {0, -b / a};
}

VELA_HD inline void quadraticRoots(scalar a, scalar b, scalar c, Root* r) {
    if (a == 0) {
        r[0] = linearRoot(b, c);
        r[1] = {4, 0};
        return;
    }
    const scalar disc = b * b / 4 - a * c;
    if (disc == 0) {
        r[0] = r[1] = linearRoot(a, b / 2);
    } else if (disc > 0) {
        const scalar x = -b / 2 - signOf(b) * sqrt(disc);
        r[0] = linearRoot(-a, x);
        r[1] = linearRoot(-x, c);
    } else {
        r[0] = r[1] = {1, 0};
    }
}

// Roots of x^3 + b x^2 + c x + d (cubicEqn(1, b, c, d).roots()).
VELA_HD inline void cubicRoots(scalar b, scalar c, scalar d, Root* r) {
    const scalar a = 1;
    const scalar p = c * a - b * b / 3;
    const scalar q = b * b * b * scalar(2) / 27 - b * c * a / 3 + d * a * a;
    const scalar disc = p * p * p / 27 + q * q / 4;
    const scalar sqrt3 = sqrt(scalar(3));
    scalar x = 0;
    if (disc == 0 && p == 0) {
        r[0] = r[1] = r[2] = linearRoot(a, b / 3);
        return;
    } else if (disc == 0) {
        if (q * b > 0) {
            x = -2 * cbrt(q / 2) - b / 3;
        } else {
            x = cbrt(q / 2) - b / 3;
            r[0] = r[1] = linearRoot(-a, x);
            r[2] = linearRoot(x * x, a * d);
            return;
        }
    } else if (disc < 0) {
        const scalar wCbRe = -q / 2, wCbIm = sqrt(-disc);
        const scalar wAbs = cbrt(hypot(wCbRe, wCbIm));
        const scalar wArg = atan2(wCbIm, wCbRe) / 3;
        const scalar wRe = wAbs * cos(wArg), wIm = wAbs * sin(wArg);
        x = b > 0 ? -wRe - fabs(wIm) * sqrt3 - b / 3 : 2 * wRe - b / 3;
    } else {
        const scalar wCb = -q / 2 - signOf(q) * sqrt(disc);
        const scalar w = cbrt(wCb);
        const scalar tt = w - p / (3 * w);
        if (p + tt * b < 0) {
            x = tt - b / 3;
        } else {
            const scalar xRe = -tt / 2 - b / 3, xIm = sqrt3 / 2 * (w + p / 3 / w);
            x = -a * a * d / (xRe * xRe + xIm * xIm);
            r[0] = linearRoot(-a, x);
            quadraticRoots(a * x, x * x + b * x, -a * d, r + 1);
            return;
        }
    }
    r[0] = linearRoot(-a, x);
    quadraticRoots(-x * x, c * x + a * d, d * x, r + 1);
}

// Sorted eigenvalues l[0] <= l[1] <= l[2] of t (rows t[i]). Returns the
// number of complex roots (OpenFOAM warns once per such root and uses 0);
// a nan root (unreachable for a monic cubic) is taken as 0.
VELA_HD inline int eigenValues(const scalar t[3][3], scalar l[3]) {
    const scalar b = -t[0][0] - t[1][1] - t[2][2];
    const scalar c = t[0][0] * t[1][1] + t[0][0] * t[2][2] + t[1][1] * t[2][2] - t[0][1] * t[1][0] - t[1][2] * t[2][1] -
                     t[2][0] * t[0][2];
    const scalar d = -t[0][0] * t[1][1] * t[2][2] - t[0][1] * t[1][2] * t[2][0] - t[0][2] * t[2][1] * t[1][0] +
                     t[0][0] * t[1][2] * t[2][1] + t[1][1] * t[2][0] * t[0][2] + t[2][2] * t[0][1] * t[1][0];
    Root r[3];
    cubicRoots(b, c, d, r);
    int nComplex = 0;
    for (int k = 0; k < 3; ++k) {
        nComplex += r[k].type == 1;
        l[k] = r[k].type == 0 ? r[k].x : r[k].type == 2 ? scalar(1e300) : r[k].type == 3 ? scalar(-1e300) : 0;
    }
    scalar tmp;
    if (l[0] > l[1]) tmp = l[0], l[0] = l[1], l[1] = tmp;
    if (l[1] > l[2]) tmp = l[1], l[1] = l[2], l[2] = tmp;
    if (l[0] > l[1]) tmp = l[0], l[0] = l[1], l[1] = tmp;
    return nComplex;
}

// OpenFOAM v2412's linearEqn/quadraticEqn/cubicEqn roots: VSMALL leading
// terms, discriminants below VSMALL taken as 0, p and the quadratic
// discriminant with fma (JLM), and complex pairs as (real part, imaginary
// part) values.
namespace v2412 {

VELA_HD inline Root linearRoot(scalar a, scalar b) {
    if (fabs(a) < scalar(1e-300)) return {4, 0};
    if (fabs(b / scalar(1e300)) >= fabs(a)) return {signOf(a) == signOf(b) ? 3 : 2, 0};
    return {0, -b / a};
}

VELA_HD inline void quadraticRoots(scalar a, scalar b, scalar c, Root* r) {
    if (fabs(a) < scalar(1e-300)) {
        r[0] = v2412::linearRoot(b, c);
        r[1] = {4, 0};
        return;
    }
    const scalar w = a * c;
    const scalar numDiscr = fma(-a, c, w) + fma(b, b / 4, -w);
    const scalar discr = fabs(numDiscr) > scalar(1e-300) ? numDiscr : scalar(0);
    if (discr > 0) {
        const scalar x = -b / 2 - signOf(b) * sqrt(discr);
        r[0] = v2412::linearRoot(-a, x);
        r[1] = v2412::linearRoot(-x, c);
    } else if (discr < 0) {
        r[0] = {1, -b / 2 / a};
        r[1] = {1, scalar(signOf(b) * sqrt(fabs(discr)) / a)};
    } else {
        r[0] = r[1] = v2412::linearRoot(a, b / 2);
    }
}

// Roots of x^3 + b x^2 + c x + d.
VELA_HD inline void cubicRoots(scalar b, scalar c, scalar d, Root* r) {
    const scalar a = 1;
    const scalar w0 = a * c;
    const scalar p = -(fma(-a, c, w0) + fma(b, b / scalar(3.0), -w0));
    const scalar q = b * b * b * scalar(2) / 27 - b * c * a / 3 + d * a * a;
    const scalar numDiscr = p * p * p / 27 + q * q / 4;
    const scalar discr = fabs(numDiscr) > scalar(1e-300) ? numDiscr : scalar(0);
    const bool threeReal = discr < 0, oneRealTwoComplex = discr > 0;
    const bool twoReal = fabs(p) > sqrt(scalar(1e-15)) && !(threeReal || oneRealTwoComplex);
    const scalar sqrt3 = sqrt(scalar(3.0));
    scalar x = 0;
    if (threeReal) {
        const scalar wCbRe = -q / 2, wCbIm = sqrt(-discr);
        const scalar wAbs = cbrt(hypot(wCbRe, wCbIm));
        const scalar wArg = atan2(wCbIm, wCbRe) / 3;
        const scalar wRe = wAbs * cos(wArg), wIm = wAbs * sin(wArg);
        x = b > 0 ? -wRe - fabs(wIm) * sqrt3 - b / 3 : 2 * wRe - b / 3;
    } else if (oneRealTwoComplex) {
        const scalar wCb = -q / 2 - signOf(q) * sqrt(discr);
        const scalar w = cbrt(wCb);
        const scalar t = w - p / (3 * w);
        if (p + t * b < 0) {
            x = t - b / 3;
        } else {
            const scalar xRe = -t / 2 - b / 3, xIm = sqrt3 / 2 * (w + p / 3 / w);
            r[0] = {0, -a * d / (xRe * xRe + xIm * xIm)};
            r[1] = {1, xRe};
            r[2] = {1, xIm};
            return;
        }
    } else if (twoReal) {
        if (q * b > 0) {
            x = -2 * cbrt(q / 2) - b / 3;
        } else {
            x = cbrt(q / 2) - b / 3;
            r[0] = r[1] = v2412::linearRoot(-a, x);
            r[2] = v2412::linearRoot(x * x, a * d);
            return;
        }
    } else {
        r[0] = r[1] = r[2] = v2412::linearRoot(a, b / 3);
        return;
    }
    r[0] = v2412::linearRoot(-a, x);
    v2412::quadraticRoots(-x * x, c * x + a * d, d * x, r + 1);
}

// Sorted eigenvalues of a symmetric tensor (eigenValues(symmTensor)): the
// sorted diagonal when the off-diagonal squares sum below ROOTSMALL; root
// values whatever their type.
VELA_HD inline void symmEigenValues(const scalar t[3][3], scalar l[3]) {
    if (t[0][1] * t[0][1] + t[0][2] * t[0][2] + t[1][2] * t[1][2] < sqrt(scalar(1e-15))) {
        l[0] = t[0][0], l[1] = t[1][1], l[2] = t[2][2];
    } else {
        const scalar b = -t[0][0] - t[1][1] - t[2][2];
        const scalar c = t[0][0] * t[1][1] + t[0][0] * t[2][2] + t[1][1] * t[2][2] - t[0][1] * t[1][0] -
                         t[1][2] * t[2][1] - t[2][0] * t[0][2];
        const scalar d = -t[0][0] * t[1][1] * t[2][2] - t[0][1] * t[1][2] * t[2][0] - t[0][2] * t[2][1] * t[1][0] +
                         t[0][0] * t[1][2] * t[2][1] + t[1][1] * t[2][0] * t[0][2] + t[2][2] * t[0][1] * t[1][0];
        Root r[3];
        v2412::cubicRoots(b, c, d, r);
        for (int k = 0; k < 3; ++k) l[k] = r[k].x;
    }
    scalar tmp;
    if (l[0] > l[1]) tmp = l[0], l[0] = l[1], l[1] = tmp;
    if (l[1] > l[2]) tmp = l[1], l[1] = l[2], l[2] = tmp;
    if (l[0] > l[1]) tmp = l[0], l[0] = l[1], l[1] = tmp;
}

}  // namespace v2412

VELA_HD inline void unitVector(scalar ev[3], scalar x, scalar y, scalar z) {
    const scalar m = sqrt(x * x + y * y + z * z);
    ev[0] = x / m, ev[1] = y / m, ev[2] = z / m;
}

// OpenFOAM v2412's polynomial solvers (rewritten after v1912): leading
// coefficients below VSMALL count as zero, discriminants below VSMALL as
// zero, products differenced with fma, and complex roots keep their real
// and imaginary parts as values.
VELA_HD inline Root linearRoot2412(scalar a, scalar b) {
    if (fabs(a) < scalar(1e-300)) return {4, 0};
    if (fabs(b / scalar(1e300)) >= fabs(a)) return {signOf(a) == signOf(b) ? 3 : 2, 0};
    return {0, -b / a};
}

VELA_HD inline void quadraticRoots2412(scalar a, scalar b, scalar c, Root* r) {
    if (fabs(a) < scalar(1e-300)) {
        r[0] = linearRoot2412(b, c);
        r[1] = {4, 0};
        return;
    }
    const scalar w = a * c;
    const scalar numDiscr = fma(-a, c, w) + fma(b, b / 4, -w);
    const scalar discr = fabs(numDiscr) > scalar(1e-300) ? numDiscr : scalar(0);
    if (discr > 0) {
        const scalar x = -b / 2 - signOf(b) * sqrt(discr);
        r[0] = linearRoot2412(-a, x);
        r[1] = linearRoot2412(-x, c);
    } else if (discr < 0) {
        r[0] = {1, -b / 2 / a};
        r[1] = {1, static_cast<scalar>(signOf(b) * sqrt(fabs(discr)) / a)};
    } else {
        r[0] = r[1] = linearRoot2412(a, b / 2);
    }
}

VELA_HD inline void cubicRoots2412(scalar b, scalar c, scalar d, Root* r) {
    const scalar a = 1;
    const scalar w0 = a * c;
    const scalar p = -(fma(-a, c, w0) + fma(b, b / scalar(3.0), -w0));
    const scalar q = b * b * b * scalar(2) / 27 - b * c * a / 3 + d * a * a;
    const scalar numDiscr = p * p * p / 27 + q * q / 4;
    const scalar discr = fabs(numDiscr) > scalar(1e-300) ? numDiscr : scalar(0);
    const bool threeReal = discr < 0;
    const bool oneRealTwoComplex = discr > 0;
    const bool twoReal = fabs(p) > sqrt(scalar(1e-15)) && !(threeReal || oneRealTwoComplex);
    const scalar sqrt3 = sqrt(scalar(3.0));
    scalar x = 0;
    if (threeReal) {
        const scalar wCbRe = -q / 2;
        const scalar wCbIm = sqrt(-discr);
        const scalar wAbs = cbrt(hypot(wCbRe, wCbIm));
        const scalar wArg = atan2(wCbIm, wCbRe) / 3;
        const scalar wRe = wAbs * cos(wArg);
        const scalar wIm = wAbs * sin(wArg);
        x = b > 0 ? -wRe - fabs(wIm) * sqrt3 - b / 3 : 2 * wRe - b / 3;
    } else if (oneRealTwoComplex) {
        const scalar wCb = -q / 2 - signOf(q) * sqrt(discr);
        const scalar w = cbrt(wCb);
        const scalar t = w - p / (3 * w);
        if (p + t * b < 0) {
            x = t - b / 3;
        } else {
            const scalar xRe = -t / 2 - b / 3;
            const scalar xIm = sqrt3 / 2 * (w + p / 3 / w);
            r[0] = {0, -a * d / (xRe * xRe + xIm * xIm)};
            r[1] = {1, xRe};
            r[2] = {1, xIm};
            return;
        }
    } else if (twoReal) {
        if (q * b > 0) {
            x = -2 * cbrt(q / 2) - b / 3;
        } else {
            x = cbrt(q / 2) - b / 3;
            r[0] = r[1] = linearRoot2412(-a, x);
            r[2] = linearRoot2412(x * x, a * d);
            return;
        }
    } else {
        r[0] = r[1] = r[2] = linearRoot2412(a, b / 3);
        return;
    }
    r[0] = linearRoot2412(-a, x);
    quadraticRoots2412(-x * x, c * x + a * d, d * x, r + 1);
}

// eigenValues(const symmTensor&) of v2412: the sorted diagonal when the
// off-diagonal part is below ROOTSMALL (3e-8), else the cubic's roots (each
// root's stored value whatever its type), sorted.
VELA_HD inline int eigenValuesSymm2412(const scalar t[3][3], scalar l[3]) {
    const auto sort3 = [](scalar* v) {
        scalar tmp;
        if (v[0] > v[1]) tmp = v[0], v[0] = v[1], v[1] = tmp;
        if (v[1] > v[2]) tmp = v[1], v[1] = v[2], v[2] = tmp;
        if (v[0] > v[1]) tmp = v[0], v[0] = v[1], v[1] = tmp;
    };
    if (t[0][1] * t[0][1] + t[0][2] * t[0][2] + t[1][2] * t[1][2] < scalar(3.0e-8)) {
        l[0] = t[0][0], l[1] = t[1][1], l[2] = t[2][2];
        sort3(l);
        return 0;
    }
    const scalar b = -t[0][0] - t[1][1] - t[2][2];
    const scalar c = t[0][0] * t[1][1] + t[0][0] * t[2][2] + t[1][1] * t[2][2] - t[0][1] * t[1][0] - t[1][2] * t[2][1] -
                     t[2][0] * t[0][2];
    const scalar d = -t[0][0] * t[1][1] * t[2][2] - t[0][1] * t[1][2] * t[2][0] - t[0][2] * t[2][1] * t[1][0] +
                     t[0][0] * t[1][2] * t[2][1] + t[1][1] * t[2][0] * t[0][2] + t[2][2] * t[0][1] * t[1][0];
    Root r[3];
    cubicRoots2412(b, c, d, r);
    int nBad = 0;
    for (int k = 0; k < 3; ++k) {
        nBad += r[k].type != 0;
        l[k] = r[k].x;
    }
    sort3(l);
    return nBad;
}

// eigenVector(T, lambda, direction1, direction2).
VELA_HD inline void eigenVector(const scalar T[3][3], scalar lambda, const scalar d1[3], const scalar d2[3],
                                scalar ev[3]) {
    const scalar small = 1e-15;
    scalar A[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) A[i][j] = T[i][j] - (i == j ? lambda : scalar(0));
    scalar sd0 = A[1][1] * A[2][2] - A[1][2] * A[2][1];
    scalar sd1 = A[2][2] * A[0][0] - A[2][0] * A[0][2];
    scalar sd2 = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    scalar m0 = fabs(sd0), m1 = fabs(sd1), m2 = fabs(sd2);
    if (m0 >= m1 && m0 >= m2 && m0 > small) {
        return unitVector(ev, 1, (A[1][2] * A[2][0] - A[2][2] * A[1][0]) / sd0,
                          (A[2][1] * A[1][0] - A[1][1] * A[2][0]) / sd0);
    } else if (m1 >= m2 && m1 > small) {
        return unitVector(ev, (A[0][2] * A[2][1] - A[2][2] * A[0][1]) / sd1, 1,
                          (A[2][0] * A[0][1] - A[0][0] * A[2][1]) / sd1);
    } else if (m2 > small) {
        return unitVector(ev, (A[0][1] * A[1][2] - A[1][1] * A[0][2]) / sd2,
                          (A[1][0] * A[0][2] - A[0][0] * A[1][2]) / sd2, 1);
    }
    sd0 = A[1][1] * d1[2] - A[1][2] * d1[1];
    sd1 = A[2][2] * d1[0] - A[2][0] * d1[2];
    sd2 = A[0][0] * d1[1] - A[0][1] * d1[0];
    m0 = fabs(sd0), m1 = fabs(sd1), m2 = fabs(sd2);
    if (m0 >= m1 && m0 >= m2 && m0 > small) {
        return unitVector(ev, 1, (A[1][2] * d1[0] - d1[2] * A[1][0]) / sd0, (d1[1] * A[1][0] - A[1][1] * d1[0]) / sd0);
    } else if (m1 >= m2 && m1 > small) {
        return unitVector(ev, (d1[2] * A[2][1] - A[2][2] * d1[1]) / sd1, 1, (A[2][0] * d1[1] - d1[0] * A[2][1]) / sd1);
    } else if (m2 > small) {
        return unitVector(ev, (A[0][1] * d1[2] - d1[1] * A[0][2]) / sd2, (d1[0] * A[0][2] - A[0][0] * d1[2]) / sd2, 1);
    }
    ev[0] = d1[1] * d2[2] - d1[2] * d2[1];
    ev[1] = d1[2] * d2[0] - d1[0] * d2[2];
    ev[2] = d1[0] * d2[1] - d1[1] * d2[0];
}

// eigenVectors(T, lambdas): rows are the eigenvectors of l[0], l[1], l[2].
VELA_HD inline void eigenVectors(const scalar T[3][3], const scalar l[3], scalar E[3][3]) {
    scalar ux[3] = {1, 0, 0}, uy[3] = {0, 1, 0}, uz[3] = {0, 0, 1}, t[3];
    eigenVector(T, l[0], uy, uz, t);
    for (int k = 0; k < 3; ++k) ux[k] = t[k];
    eigenVector(T, l[1], uz, ux, t);
    for (int k = 0; k < 3; ++k) uy[k] = t[k];
    eigenVector(T, l[2], ux, uy, t);
    for (int k = 0; k < 3; ++k) uz[k] = t[k];
    for (int k = 0; k < 3; ++k) E[0][k] = ux[k], E[1][k] = uy[k], E[2][k] = uz[k];
}

}  // namespace vela::foamEigen
