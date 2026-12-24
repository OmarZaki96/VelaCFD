// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Area and centre of a piece of a face (OpenFOAM 13 patchToPatches part):
// pieces add with area-magnitude weighted centres, and a polygon's area and
// centre come from face::areaAndCentreStabilised, which blends the
// triangle-weighted centroid with the point average by the round-off error
// fraction of the normal area.
#pragma once

#include <cmath>
#include <limits>
#include <vector>

#include "ncc_vec.hpp"

namespace vela::ncc {

// A value and its accumulated round-off estimate (OpenFOAM scalarAndError).
struct Err {
    double v = 0, e = 0;
    static Err of(double x) { return {x, kSmall * std::fabs(x)}; }
};
inline Err operator-(const Err& a) { return {-a.v, a.e}; }
inline Err& operator+=(Err& a, const Err& b) {
    a.v += b.v;
    a.e += std::fabs(b.e);
    return a;
}
inline Err operator+(Err a, const Err& b) { return a += b; }
inline Err operator-(Err a, const Err& b) { return a += -b; }
inline Err operator*(Err a, const Err& b) {
    a.e = std::fabs(a.v * a.e) + std::fabs(b.v * b.e);
    a.v *= b.v;
    return a;
}
inline Err operator/(Err a, const Err& b) {
    a.e = std::fabs(a.e / b.v) + std::fabs(b.e / (b.v * b.v));
    a.v /= b.v;
    return a;
}
struct E3 {
    Err x, y, z;
    static E3 of(const D3& p) { return {Err::of(p.x), Err::of(p.y), Err::of(p.z)}; }
};
inline E3 operator-(const E3& a, const E3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline E3 cross(const E3& a, const E3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline Err dot(const E3& a, const E3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

// Area and centre (centre NaN for an empty part).
struct Part {
    D3 area{};
    D3 centre{NAN, NAN, NAN};
    Part() = default;
    Part(const D3& a, const D3& c) : area(a), centre(c) {}
    Part operator-() const { return {-area, centre}; }
    Part& operator+=(const Part& p) {
        const double m = mag(area), mp = mag(p.area);
        area = area + p.area;
        centre = m == 0 ? p.centre : mp == 0 ? centre : (m * centre + mp * p.centre) / (m + mp);
        return *this;
    }
    Part& operator-=(const Part& p) { return *this += -p; }
};

// The area and centre of the polygon ps (face::areaAndCentreStabilised).
template <class Points>
Part polygonPart(const Points& ps) {
    const std::size_t n = ps.size();
    if (n == 3) {
        // face::areaAndCentre of a triangle
        return {(1.0 / 2.0) * cross(ps[1] - ps[0], ps[2] - ps[0]), (1.0 / 3.0) * (ps[0] + ps[1] + ps[2])};
    }
    D3 pAvg{};
    for (std::size_t i = 0; i < n; ++i) pAvg += ps[i];
    pAvg = pAvg / double(n);
    const E3 avg = E3::of(pAvg);
    E3 sumA{};
    for (std::size_t i = 0; i < n; ++i) {
        const E3 p = E3::of(ps[i]), q = E3::of(ps[(i + 1) % n]);
        const E3 a = cross(q - p, avg - p);
        sumA.x += a.x;
        sumA.y += a.y;
        sumA.z += a.z;
    }
    // normalised(sumA)
    const Err ms = sumA.x * sumA.x + sumA.y * sumA.y + sumA.z * sumA.z;
    const double sq = std::sqrt(ms.v);
    const Err magA{sq, 0.5 * sq * ms.e};
    const E3 hat = magA.v > 0 ? E3{sumA.x / magA, sumA.y / magA, sumA.z / magA} : E3{};
    Err sumAn{};
    D3 sumAnc{};
    for (std::size_t i = 0; i < n; ++i) {
        const E3 p = E3::of(ps[i]), q = E3::of(ps[(i + 1) % n]);
        const E3 a = cross(q - p, avg - p);
        const D3 c = ps[i] + ps[(i + 1) % n] + pAvg;
        const Err an = dot(a, hat);
        sumAn += an;
        sumAnc += an.v * c;
    }
    Part r{(1.0 / 2.0) * D3{sumA.x.v, sumA.y.v, sumA.z.v}, pAvg};
    if (sumAn.v >= kVSmall) {
        const double f = mn(mx(sumAn.e / sumAn.v, 0.0), 1.0);
        r.centre = (1 - f) * (1.0 / 3.0) * sumAnc / sumAn.v + f * pAvg;
    }
    return r;
}

// face::area of the polygon ps.
template <class Points>
D3 polygonArea(const Points& ps) {
    const std::size_t n = ps.size();
    if (n == 3) return (1.0 / 2.0) * cross(ps[1] - ps[0], ps[2] - ps[0]);
    D3 pAvg{};
    for (std::size_t i = 0; i < n; ++i) pAvg += ps[i];
    pAvg = pAvg / double(n);
    D3 sumA{};
    for (std::size_t i = 0; i < n; ++i) sumA += cross(ps[(i + 1) % n] - ps[i], pAvg - ps[i]);
    return (1.0 / 2.0) * sumA;
}

// face::centre of the polygon ps (face::areaAndCentre's centre).
template <class Points>
D3 polygonCentre(const Points& ps) {
    const std::size_t n = ps.size();
    if (n == 3) return (1.0 / 3.0) * (ps[0] + ps[1] + ps[2]);
    D3 pAvg{};
    for (std::size_t i = 0; i < n; ++i) pAvg += ps[i];
    pAvg = pAvg / double(n);
    D3 sumA{};
    for (std::size_t i = 0; i < n; ++i) sumA += cross(ps[(i + 1) % n] - ps[i], pAvg - ps[i]);
    const double m = mag(sumA);
    const D3 hat = m > 0 ? sumA / m : D3{};
    double sumAn = 0;
    D3 sumAnc{};
    for (std::size_t i = 0; i < n; ++i) {
        const D3 a = cross(ps[(i + 1) % n] - ps[i], pAvg - ps[i]);
        const D3 c = ps[i] + ps[(i + 1) % n] + pAvg;
        const double an = dot(a, hat);
        sumAn += an;
        sumAnc += an * c;
    }
    return sumAn > kVSmall ? (1.0 / 3.0) * sumAnc / sumAn : pAvg;
}

inline D3 normalised(const D3& v) {
    const double m = mag(v);
    return m > 0 ? v / m : D3{};
}

}  // namespace vela::ncc
