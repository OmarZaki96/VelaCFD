// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The random streams and size distributions of OpenFOAM Foundation (13)
// clouds, reproduced so that its injection models draw the same numbers:
//  - the generator is the same 48-bit linear congruential generator as
//    v1912's (multiplier 0x5DEECE66D, increment 0xB, seed s loaded as
//    (s << 16) + 0x330E, 31-bit outputs: the state >> 17), but a scalar in
//    [0, 1) is ONE output divided by 2^31 (v1912 combines two), and a
//    child generator (generator()) is seeded with the parent's next output;
//  - the distributions sample for the injection's size exponent sampleQ
//    (uniformParcelSize nParticle 0, surfaceArea 2, volume 3) from a
//    distribution given for the exponent Q: q = sampleQ - Q.
// Host code: a cloud draws sequentially, in parcel order.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::lagrangian {

class Random13 {
public:
    // A non-global generator: in a decomposed run the seed is offset by
    // (UINT64_MAX/nProcs)*myProcNo (randomGenerator::seed::x(false)).
    explicit Random13(std::uint64_t seed = 0) : x_(((seed + procOffset()) << 16) + 0x330EULL) {}

    // The offset of this processor's seeds (set once when the run is
    // decomposed; 0 in serial).
    static std::uint64_t& procOffset() {
        static std::uint64_t offset = 0;
        return offset;
    }
    static void setProcessor(int rank, int nProcs) {
        procOffset() =
            nProcs > 1 ? (UINT64_MAX / static_cast<std::uint64_t>(nProcs)) * static_cast<std::uint64_t>(rank) : 0;
    }

    VELA_HD std::uint64_t sample() {
        x_ = (kA * x_ + kC) % kM;
        return x_ >> 17;
    }
    VELA_HD double scalar01() { return static_cast<double>(sample()) / static_cast<double>(kM >> 17); }
    // A generator seeded with the next output.
    Random13 generator() { return Random13(sample()); }
    // The state, to continue the stream elsewhere (CloudRandom::setState
    // runs the same generator on the device).
    std::uint64_t state() const { return x_; }
    void setState(std::uint64_t s) { x_ = s; }

private:
    static constexpr std::uint64_t kA = 0x5DEECE66DULL, kC = 0xBULL, kM = std::uint64_t(1) << 48;
    std::uint64_t x_;
};

// OpenFOAM 13's standardNormal::approxErfInv (a = 0.147, small = DBL_EPSILON).
VELA_HD inline double approxErfInv13(double y) {
    constexpr double a = 0.147, pi = 3.14159265358979323846, small = 2.220446049250313080847e-16;
    const double l = std::log(std::max(1 - y * y, small / 2)), b = 2 / (pi * a) + l / 2;
    return (y >= 0 ? 1.0 : -1.0) * std::sqrt(-b + std::sqrt(b * b - l / a));
}
// standardNormal::approxErf.
VELA_HD inline double approxErf13(double x) {
    constexpr double a = 0.147, pi = 3.14159265358979323846;
    return (x >= 0 ? 1.0 : -1.0) * std::sqrt(1 - std::exp(-(x * x) * (4 / pi + a * (x * x)) / (1 + a * (x * x))));
}

// OpenFOAM 13's distributions::standardNormal: one uniform sample s per
// draw, inverted with the approximate inverse error function:
// sqrt(2) erfInv(2 s - 1).
VELA_HD inline double standardNormal13(Random13& rnd) {
    const double s = rnd.scalar01();
    return approxErfInv13(2 * s - 1) * std::sqrt(2.0);
}

// x^e for an integer e (OpenFOAM's integerPow: binary exponentiation of x,
// or of 1/x for a negative exponent).
inline double integerPow13(double x, int e) {
    if (e == 0) return 1;
    double xx = e > 0 ? x : 1 / x;
    double y = 1;
    for (int i = e; i != 0; i /= 2) {
        if (i % 2) y *= xx;
        xx *= xx;
    }
    return y;
}

// A size distribution with its own generator.
struct Distribution13 {
    enum Type { fixedValue, tabulatedDensity, RosinRammler, normal, unintegrable };
    Type type = fixedValue;
    Random13 rnd;
    double value = 0;                                           // fixedValue
    std::vector<double> x, PDF, CDF;                            // tabulatedDensity (for q)
    double min = 0, max = 0, d = 0, n = 0, Phi0 = 0, Phi1 = 0;  // RosinRammler (q = 0)
    double mu = 0, sigma = 0;                                   // normal

    double sample() {
        switch (type) {
            case fixedValue:
                return value;
            case tabulatedDensity: {
                const double s = rnd.scalar01();
                std::size_t i = 0;
                for (; i < x.size() && CDF[i + 1] < s; ++i) {
                }
                return sampleInterval(x[i], x[i + 1], PDF[i], PDF[i + 1], CDF[i], CDF[i + 1], s);
            }
            case RosinRammler: {
                const double s = rnd.scalar01();
                const double PhiS = (1 - s) * Phi0 + s * Phi1;
                return d * std::pow(-std::log(-PhiS), 1 / n);
            }
            case normal: {
                // normal::sampleForZeroQ.
                const double s = rnd.scalar01();
                const double PhiS = (1 - s) * Phi0 + s * Phi1;
                return approxErfInv13(2 * PhiS - 1) * sigma * std::sqrt(2.0) + mu;
            }
            case unintegrable: {
                // unintegrable::sample: equal CDF intervals of the table.
                const double s = rnd.scalar01();
                const double dCDF = 1.0 / static_cast<double>(x.size() - 1);
                const auto i = static_cast<std::size_t>(std::floor(s / dCDF));
                return sampleInterval(x[i], x[i + 1], PDF[i], PDF[i + 1], static_cast<double>(i) * dCDF,
                                      static_cast<double>(i + 1) * dCDF, s);
            }
        }
        return value;
    }

    // tabulatedDensity: x and the density at x for the exponent Q, sampled
    // for exponent q = sampleQ - Q.
    void setTabulated(const std::vector<double>& xs, const std::vector<double>& density, int q) {
        type = tabulatedDensity;
        x = xs;
        PDF.resize(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) PDF[i] = integerPow13(x[i], q) * density[i];
        CDF.assign(x.size(), 0.0);
        for (std::size_t i = 1; i < x.size(); ++i) CDF[i] = CDF[i - 1] + (x[i] - x[i - 1]) * (PDF[i] + PDF[i - 1]) / 2;
        const double last = CDF.back();
        for (double& v : PDF) v /= last;
        for (double& v : CDF) v /= last;
    }
    // RosinRammler for q = 0: Phi(x) = -exp(-(x/d)^n).
    void setRosinRammler(double lo, double hi, double dd, double nn) {
        type = RosinRammler;
        min = lo;
        max = hi;
        d = dd;
        n = nn;
        Phi0 = -std::exp(-std::pow(lo / d, n));
        Phi1 = -std::exp(-std::pow(hi / d, n));
    }

    // normal (min, max, mu, sigma) sampled for the exponent q: the error
    // function for q = 0, else OpenFOAM's unintegrable table of 2^level + 1
    // points (level 16) with equal CDF intervals.
    void setNormal(double lo, double hi, double m, double s, int q = 0, int level = 16) {
        min = lo;
        max = hi;
        mu = m;
        sigma = s;
        auto PhiZero = [&](double v) { return (1 + approxErf13((v - mu) / (sigma * std::sqrt(2.0)))) / 2; };
        if (q == 0) {
            type = normal;
            Phi0 = PhiZero(lo);
            Phi1 = PhiZero(hi);
            return;
        }
        type = unintegrable;
        const double sqrt2Pi = std::sqrt(2 * 3.14159265358979323846);
        auto phi = [&](const std::vector<double>& xs, std::vector<double>& out) {
            out.resize(xs.size());
            for (std::size_t i = 0; i < xs.size(); ++i) {
                const double z = (xs[i] - mu) / sigma;
                out[i] = integerPow13(xs[i], q) / (sigma * sqrt2Pi) * std::exp(-(z * z) / 2);
            }
        };
        auto integrate = [](const std::vector<double>& xs, const std::vector<double>& y, std::vector<double>& out) {
            out.resize(xs.size());
            out[0] = 0;
            for (std::size_t i = 1; i < xs.size(); ++i)
                out[i] = out[i - 1] + (xs[i] - xs[i - 1]) * (y[i] + y[i - 1]) / 2;
        };
        // unintegrable::x(): points of equal CDF intervals, iterated.
        const std::size_t np = (std::size_t(1) << level) + 1;
        x.resize(np);
        for (std::size_t i = 0; i < np; ++i) {
            const double f = static_cast<double>(i) / static_cast<double>(np + 1);
            x[i] = (1 - f) * min + f * max;
        }
        constexpr double small = 2.220446049250313080847e-16;
        const double tol = std::sqrt(std::sqrt(small * (small * small)));
        const int nIter = static_cast<int>(std::ceil(std::log2(1 / tol)));
        std::vector<double> ph, Ph, xPrev;
        for (int iter = 0; iter < nIter; ++iter) {
            phi(x, ph);
            integrate(x, ph, Ph);
            const double dPhi = (Ph.back() - Ph.front()) / static_cast<double>(np - 1);
            xPrev = x;
            x.front() = min;
            for (std::size_t i0 = 0, i = 1; i0 < np - 1; ++i0) {
                while (i < np && Ph[i0 + 1] > static_cast<double>(i) * dPhi) {
                    const double xNext = sampleInterval(xPrev[i0], xPrev[i0 + 1], ph[i0], ph[i0 + 1], Ph[i0],
                                                        Ph[i0 + 1], static_cast<double>(i) * dPhi);
                    x[i] = (x[i] + xNext) / 2;
                    ++i;
                }
            }
            x.back() = max;
        }
        // PDF = phi/(Phi01[1] - Phi01[0]).
        phi(x, ph);
        integrate(x, ph, Ph);
        const double norm = Ph.back() - Ph.front();
        PDF.resize(np);
        for (std::size_t i = 0; i < np; ++i) PDF[i] = ph[i] / norm;
    }

private:
    // standardNormal::approxErf and approxErfInv (a = 0.147; OpenFOAM 13's
    // small is DBL_EPSILON; sign(0) is 1).
    static double approxErf(double x) {
        constexpr double a = 0.147, pi = 3.14159265358979323846;
        const double x2 = x * x;
        return (x >= 0 ? 1.0 : -1.0) * std::sqrt(1 - std::exp(-x2 * (4 / pi + a * x2) / (1 + a * x2)));
    }
    static double approxErfInv(double y) {
        constexpr double a = 0.147, pi = 3.14159265358979323846, small = 2.2204460492503131e-16;
        const double l = std::log(std::max(1 - y * y, small / 2)), b = 2 / (pi * a) + l / 2;
        return (y >= 0 ? 1.0 : -1.0) * std::sqrt(-b + std::sqrt(b * b - l / a));
    }
    // unintegrable::sampleInterval: the root in (0, 1) of the quadratic of
    // a linear density, else the linear guess.
    static double sampleInterval(double x0, double x1, double phi0, double phi1, double Phi0, double Phi1, double s) {
        double f = (s - Phi0) / (Phi1 - Phi0);
        const double a = (x1 - x0) * (phi1 - phi0) / 2;
        const double b = Phi1 - Phi0 - a;
        const double c = Phi0 - s;
        double r[2];
        bool real[2];
        quadraticRoots(a, b, c, r, real);
        for (int k = 0; k < 2; ++k)
            if (real[k] && r[k] > 0 && r[k] < 1) f = r[k];
        return (1 - f) * x0 + f * x1;
    }
    // linearEqn(a, b)::roots: -b/a, not real for a = 0 or |b/vGreat| >= |a|.
    static void linearRoot(double a, double b, double& r, bool& real) {
        real = !(a == 0) && !(std::abs(b / 1e300) >= std::abs(a));
        r = real ? -b / a : 0;
    }
    // quadraticEqn(a, b, c)::roots(): the root with the smaller round-off
    // first, the other from the product of the roots.
    static void quadraticRoots(double a, double b, double c, double* r, bool* real) {
        if (a == 0) {
            linearRoot(b, c, r[0], real[0]);
            real[1] = false;
            r[1] = 0;
            return;
        }
        const double disc = b * b / 4 - a * c;
        if (disc == 0) {
            linearRoot(a, b / 2, r[0], real[0]);
            r[1] = r[0];
            real[1] = real[0];
        } else if (disc > 0) {
            const double x = -b / 2 - (b >= 0 ? 1.0 : -1.0) * std::sqrt(disc);
            linearRoot(-a, x, r[0], real[0]);
            linearRoot(-x, c, r[1], real[1]);
        } else {
            real[0] = real[1] = false;
            r[0] = r[1] = 0;
        }
    }
};

}  // namespace vela::lagrangian
