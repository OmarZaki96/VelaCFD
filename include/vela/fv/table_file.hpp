// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Time tables read from files (timeDataFileName of tabulatedAcceleration
// and tabulated6DoFMotion): ((t (...)) ...), interpolated with the spline
// OpenFOAM v1912 uses for them.

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::fv {

// A file name with $FOAM_CASE, ${FOAM_CASE}, <case>, <constant> and
// <system> expanded; relative names are taken from the case directory.
std::string expandCasePath(std::string p, const std::string& caseDir);

// The numbers of a table file in order: the FoamFile header, comments,
// brackets and a leading row count are skipped.
std::vector<double> readTableNumbers(const std::string& path, const std::string& where);

// Interval of `time` in the increasing times `t` (n >= 2, t.front() <= time
// <= t.back()) and its local parameter s in [0, 1].
inline std::size_t tableInterval(const std::vector<double>& t, double time, scalar& s) {
    std::size_t i = static_cast<std::size_t>(std::upper_bound(t.begin(), t.end(), time) - t.begin());
    i = std::min(std::max(i, std::size_t(1)), t.size() - 1) - 1;
    s = static_cast<scalar>((time - t[i]) / (t[i + 1] - t[i]));
    return i;
}

// Catmull-Rom spline in the interval's local parameter s between y1 and y2
// (y0, y3 the neighbours; at either end of a table the missing one is
// extrapolated linearly, 2 y1 - y2 or 2 y2 - y1), whatever the spacing of
// the times, as OpenFOAM v1912 interpolates these tables.
template <class T>
T catmullRom(const T& y0, const T& y1, const T& y2, const T& y3, scalar s) {
    return scalar(0.5) * (scalar(2) * y1 + (y2 - y0) * s +
                          (scalar(2) * y0 - scalar(5) * y1 + scalar(4) * y2 - y3) * (s * s) +
                          (scalar(3) * y1 - y0 - scalar(3) * y2 + y3) * (s * s * s));
}

// The spline value at interval i of rows v (each row a T).
template <class T>
T tableSpline(const std::vector<T>& v, std::size_t i, scalar s) {
    const std::size_t n = v.size();
    const T& y1 = v[i];
    const T& y2 = v[i + 1];
    const T y0 = i > 0 ? v[i - 1] : scalar(2) * y1 - y2;
    const T y3 = i + 2 < n ? v[i + 2] : scalar(2) * y2 - y1;
    return catmullRom(y0, y1, y2, y3, s);
}

}  // namespace vela::fv
