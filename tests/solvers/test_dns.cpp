// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Building blocks of dnsFoam: the random number generator (OpenFOAM's
// Random: drand48 engine, uniform_real_distribution) and the box Fourier
// transform with its wave-number renumbering. The solver itself is
// validated against OpenFOAM v1912 in openfoam_validation.sh (boxTurb16).
#include <cmath>
#include <complex>
#include <vector>

#include "solver_test_util.hpp"
#include "vela/solvers/dns.hpp"

using namespace vela;

namespace {

void testRandom() {
    solvers::DnsRandom r;
    // (x1 >> 17 + (x2 >> 17) 2^31) / 2^62 for the drand48 sequence from
    // seed 123456 (x0 = 123456 << 16 | 0x330e).
    CHECK(r.scalar01() == 0.6702556465476037);
    solvers::DnsRandom a, b;
    for (int i = 0; i < 5; ++i) CHECK(a.gaussNormal() == b.gaussNormal());
}

void testTransform() {
    const std::array<int, 3> nn{4, 2, 6};
    const std::size_t n = 4 * 2 * 6;
    std::vector<std::complex<double>> f(n);
    for (std::size_t i = 0; i < n; ++i) f[i] = {std::sin(0.3 * i), std::cos(0.7 * i)};
    auto g = f;
    solvers::dnsTransform(g, nn, -1);
    solvers::dnsTransform(g, nn, +1);
    double err = 0;
    for (std::size_t i = 0; i < n; ++i) err = std::max(err, std::abs(g[i] / double(n) - f[i]));
    CHECK(err < 1e-13);
    // A unit amplitude at the centre (zero wave number after renumbering)
    // reverse-transforms to a constant field.
    std::vector<std::complex<double>> d(n, 0.0);
    d[2 * 2 * 6 + 1 * 6 + 3] = 1.0;  // (nn0/2, nn1/2, nn2/2)
    solvers::dnsTransform(d, nn, +1);
    double dev = 0;
    for (const auto& v : d) dev = std::max(dev, std::abs(v - std::complex<double>(1.0)));
    CHECK(dev < 1e-14);
}

// OpenFOAM 13's transform (OUForce): forward then reverse is the identity
// (each scales by 1/sqrt(N)); a unit amplitude at the centre (the zero wave
// number) reverse-transforms to the constant 1/sqrt(N), and one at the
// next wave number along the last direction to exp(-i 2 pi k / n2) (the
// Numerical Recipes sign: forward exp(+i), opposite to v1912's FFTW).
void testFoundationFft() {
    const std::array<int, 3> nn{4, 2, 8};
    const std::size_t n = 4 * 2 * 8;
    std::vector<std::complex<double>> f(n);
    for (std::size_t i = 0; i < n; ++i) f[i] = {std::sin(0.3 * i), std::cos(0.7 * i)};
    auto g = f;
    solvers::foundationFft(g, nn, +1);
    solvers::foundationFft(g, nn, -1);
    double err = 0;
    for (std::size_t i = 0; i < n; ++i) err = std::max(err, std::abs(g[i] - f[i]));
    CHECK(err < 1e-13);
    const std::size_t centre = 2 * 2 * 8 + 1 * 8 + 4;
    std::vector<std::complex<double>> d(n, 0.0), e(n, 0.0);
    d[centre] = 1.0;
    e[centre + 1] = 1.0;
    solvers::foundationFft(d, nn, -1);
    solvers::foundationFft(e, nn, -1);
    const double r = 1 / std::sqrt(double(n));
    double dev = 0;
    for (std::size_t i = 0; i < n; ++i) {
        dev = std::max(dev, std::abs(d[i] - std::complex<double>(r)));
        const double k = double(i % 8);
        dev = std::max(dev, std::abs(e[i] - r * std::polar(1.0, -2 * 3.14159265358979323846 * k / 8)));
    }
    CHECK(dev < 1e-14);
}

}  // namespace

int main() {
    testRandom();
    testTransform();
    testFoundationFft();
    return vela::test::failures() == 0 ? 0 : 1;
}
