// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Minimal, dependency-free test helpers. Each test is its own executable,
// registered with vela_add_test(); a non-zero exit code means failure.

#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>

#include "vela/core/config.hpp"

namespace vela::test {
inline int& failures() {
    static int n = 0;
    return n;
}

// Picks a tolerance by precision: tol(1e-13, 1e-5) is 1e-13 in double
// builds and 1e-5 in VELA_SINGLE_PRECISION builds.
constexpr double tol(double forDouble, double forSingle) {
    return std::numeric_limits<vela::scalar>::digits > 30 ? forDouble : forSingle;
}
}  // namespace vela::test

#define CHECK(cond)                                                              \
    do {                                                                         \
        if (!(cond)) {                                                           \
            std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond); \
            ++::vela::test::failures();                                          \
        }                                                                        \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                                          \
    do {                                                                                               \
        const double va_ = static_cast<double>(a), vb_ = static_cast<double>(b);                       \
        if (!(std::abs(va_ - vb_) <= (tol))) {                                                         \
            std::fprintf(stderr, "%s:%d: CHECK_NEAR failed: %s=%.17g vs %s=%.17g (tol %g)\n", __FILE__, \
                         __LINE__, #a, va_, #b, vb_, static_cast<double>(tol));                        \
            ++::vela::test::failures();                                                                \
        }                                                                                              \
    } while (0)

// Wraps a test body: catches exceptions and turns the failure count into an
// exit code.
#define VELA_TEST_MAIN(body)                                              \
    int main() {                                                          \
        try {                                                             \
            body();                                                       \
        } catch (const std::exception& e) {                               \
            std::fprintf(stderr, "uncaught exception: %s\n", e.what());   \
            return 2;                                                     \
        }                                                                 \
        if (::vela::test::failures()) {                                   \
            std::fprintf(stderr, "%d check(s) failed\n", ::vela::test::failures()); \
            return 1;                                                     \
        }                                                                 \
        std::printf("OK\n");                                              \
        return 0;                                                         \
    }
