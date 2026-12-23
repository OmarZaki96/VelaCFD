// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <string>
#include <vector>

namespace vela::io {

// Evaluate a scalar expression as written in an OpenFOAM "#eval" directive:
// numbers, + - * / and unary signs, ^ for powers, parentheses and the usual
// functions (sin cos tan asin acos atan atan2 sinh cosh tanh sqrt cbrt exp
// log log10 pow mag abs sign floor ceil round min max hypot degToRad radToDeg
// pi()), comparisons, && || ! and the ?: conditional (1 and 0 for true
// and false, as OpenFOAM's expressions). Throws std::runtime_error on a syntax error or an unknown name.
double evaluateExpression(const std::string& text);
// The same with vectors: vector(x, y, z), vector sums, scalar products and
// quotients, & (dot), ^ between vectors (cross) and mag/magSqr of a vector.
// One value for a scalar result, three for a vector.
std::vector<double> evaluateExpressionValue(const std::string& text);
// The same with OpenFOAM v2412's Function1 `expression` arguments: arg()
// and time() are both `arg` (the condition's time).
std::vector<double> evaluateExpressionValue(const std::string& text, double arg);

}  // namespace vela::io
