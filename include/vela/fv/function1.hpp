// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Functions of one variable (time), read from OpenFOAM Function1 entries:
//
//   key 5;                         key constant (1 0 0);
//   key table ((0 0) (1 2));       key { type table; values ((0 0) (1 2)); }
//   key sine;  keyCoeffs { amplitude 1; frequency 2; scale 1; level 0; }
//   key linearRamp; ... start 0; duration 2;   (coefficients may also sit
//                                               next to the entry)
//
// Supported types: constant, uniform, zero, one, table, csvFile, tableFile (linear or step
// interpolation; outOfBounds clamp, error, warn, repeat), polynomial,
// sine, square, linearRamp, quadraticRamp, halfCosineRamp, quarterSineRamp,
// quarterCosineRamp, squarePulse, step, expression (v2412). Evaluated on the host (a boundary condition calls it
// once per update and fills its device arrays with the result).

#include <memory>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::fv {

// OpenFOAM 13 Function1 arguments in user units: while one of these is
// alive, the x-quantities read from dictionaries without their own units
// (table and csv arguments, repeat period/start, squarePulse and ramp
// start/duration) are taken in a unit of `seconds` seconds and stored in
// seconds, as OpenFOAM 13 reads them with the time's user unit (a solid
// body motion in an engine case: crank-angle degrees).
class Function1ArgumentUnit {
public:
    explicit Function1ArgumentUnit(double seconds);
    ~Function1ArgumentUnit();
    Function1ArgumentUnit(const Function1ArgumentUnit&) = delete;
    Function1ArgumentUnit& operator=(const Function1ArgumentUnit&) = delete;
    static double seconds();

private:
    double previous_;
};

template <class T>
class Function1 {
public:
    virtual ~Function1() = default;
    virtual T value(double x) const = 0;
    // Type name as written in the case file.
    virtual std::string type() const = 0;
    // True if value() does not depend on x.
    virtual bool isConstant() const { return false; }
    // A table with linear interpolation, clamped at its ends: its points
    // (for device evaluation as tableValue below). False for other types.
    virtual bool linearTable(std::vector<double>& /*x*/, std::vector<T>& /*y*/) const { return false; }
    // The integral from x1 to x2, for the types OpenFOAM v1912 integrates
    // (constant, table inside its range, polynomial); integrable() says
    // whether integrate() is available.
    virtual bool integrable() const { return false; }
    virtual T integrate(double x1, double x2) const;

    // Reads entry `key` of `dict`. Throws with the entry path for unknown
    // types or malformed coefficients.
    static std::unique_ptr<Function1<T>> New(const std::string& key, const io::Dictionary& dict);
    // Like New, but returns `deflt` as a constant when the entry is absent.
    static std::unique_ptr<Function1<T>> NewOrDefault(const std::string& key, const io::Dictionary& dict,
                                                      const T& deflt);
    // OpenFOAM's interpolationTable built from a dictionary: `file` (read
    // with the openFoam reader), outOfBounds (default warn), linear
    // interpolation.
    static std::unique_ptr<Function1<T>> InterpolationTable(const io::Dictionary& dict);
};

// Supported type names, for diagnostics.
std::vector<std::string> supportedFunction1Types();

}  // namespace vela::fv
