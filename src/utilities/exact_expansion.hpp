// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Exact floating-point expansion arithmetic (error-free sums and
// products) for the robust geometric predicates of Vela's Delaunay
// triangulations. An expansion is a sum of non-overlapping doubles stored
// in increasing magnitude; its sign is that of the last non-zero one.
#pragma once

#include <cmath>
#include <vector>

namespace vela::utilities::delaunay::exact {

using Exp = std::vector<double>;

inline void twoSum(double a, double b, double& x, double& y) {
    x = a + b;
    const double bv = x - a;
    const double av = x - bv;
    y = (a - av) + (b - bv);
}

inline void twoProd(double a, double b, double& x, double& y) {
    x = a * b;
    y = std::fma(a, b, -x);
}

inline Exp grow(const Exp& e, double b) {
    Exp out;
    out.reserve(e.size() + 1);
    double q = b;
    for (double ei : e) {
        double s, h;
        twoSum(q, ei, s, h);
        if (h != 0) out.push_back(h);
        q = s;
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

inline Exp add(const Exp& e, const Exp& f) {
    Exp r = e;
    for (double fi : f) r = grow(r, fi);
    return r;
}

inline Exp scale(const Exp& e, double b) {
    Exp out;
    if (e.empty()) return out;
    double q, h;
    twoProd(e[0], b, q, h);
    if (h != 0) out.push_back(h);
    for (std::size_t i = 1; i < e.size(); ++i) {
        double t1, t0;
        twoProd(e[i], b, t1, t0);
        double q2;
        twoSum(q, t0, q2, h);
        if (h != 0) out.push_back(h);
        twoSum(t1, q2, q, h);
        if (h != 0) out.push_back(h);
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

inline Exp mul(const Exp& e, const Exp& f) {
    Exp r{0.0};
    for (double fi : f) r = add(r, scale(e, fi));
    return r;
}

inline Exp diff(double a, double b) {
    double x, y;
    twoSum(a, -b, x, y);
    if (y == 0) return Exp{x};
    return Exp{y, x};
}

inline int signOf(const Exp& e) {
    for (auto it = e.rbegin(); it != e.rend(); ++it)
        if (*it != 0) return *it > 0 ? 1 : -1;
    return 0;
}

}  // namespace vela::utilities::delaunay::exact
