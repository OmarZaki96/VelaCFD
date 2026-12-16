// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <string>

namespace vela::io {

// Evaluate the C++ expression of an OpenFOAM "#calc" directive (after its
// $variables were substituted) and return what OpenFOAM writes for it with
// `os << (expr)` at `precision` significant digits: a number, or a vector
// "(x y z)". Supports scalars, vectors (vector(x, y, z) or "(x y z)") and
// tensors; + - * / & between them, unary signs, parentheses and the
// functions sqrt sqr pow sin cos tan asin acos atan atan2 exp log log10 mag
// magSqr ceil floor round min max degToRad radToDeg scalar label vector
// cmptProduct cmptSqr cmptMag Rx Ry Rz transform. Integer literals are
// integers, as in C++ (1/2 is 0). Throws std::runtime_error when the
// expression is outside that subset.
std::string evaluateCalc(const std::string& text, int precision);

}  // namespace vela::io
