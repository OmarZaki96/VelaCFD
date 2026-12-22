// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The random stream of OpenFOAM v1912's clouds (Foam::Random), reproduced
// so that stochastic cloud models draw the same numbers: a 48-bit linear
// congruential generator (drand48's multiplier 0x5DEECE66D, increment 0xB,
// seed s loaded as (s << 16) | 0x330E, 31-bit outputs: the state >> 17),
// turned into doubles in [0, 1) the way the GNU C++ library's
// uniform_real_distribution<double> does: two outputs, (x0 + x1 2^31)/2^62.
// Runs on the host: the draws of a cloud are sequential, in parcel order.

#include <cmath>
#include <cstdint>
#include <limits>

#include "vela/core/config.hpp"

namespace vela::lagrangian {

class CloudRandom {
public:
    explicit VELA_HD CloudRandom(std::uint32_t seed = 0) { reset(seed); }
    VELA_HD void reset(std::uint32_t seed) {
        state_ = ((static_cast<std::uint64_t>(seed) << 16) | 0x330EULL) & kMask;
        hasGauss_ = false;
        gauss_ = 0;
    }

    VELA_HD std::uint32_t next31() {
        state_ = (kA * state_ + kC) & kMask;
        return static_cast<std::uint32_t>(state_ >> 17);
    }
    // Random::sample01<scalar>() (Random::scalar01).
    VELA_HD double sample01() {
        constexpr double r = 2147483648.0;  // 2^31: max() - min() + 1
        double sum = 0, tmp = 1;
        for (int k = 0; k < 2; ++k) {
            sum += static_cast<double>(next31()) * tmp;
            tmp *= r;
        }
        double v = sum / tmp;
        if (v >= 1) v = 0.99999999999999989;  // nextafter(1, 0)
        return v * (1.0 - 0.0) + 0.0;
    }

    // OpenFOAM 13's randomGenerator::scalar01: one output over 2^31.
    VELA_HD double sample01Of13() { return static_cast<double>(next31()) / 2147483648.0; }
    // The generator's state (to run a Random13 stream on the device).
    VELA_HD std::uint64_t state() const { return state_; }
    VELA_HD void setState(std::uint64_t s) {
        state_ = s & kMask;
        hasGauss_ = false;
    }

    // Random::GaussNormal<scalar>(): Marsaglia's polar method, the second
    // value of each pair cached for the next call.
    VELA_HD double GaussNormal() {
        if (hasGauss_) {
            hasGauss_ = false;
            return gauss_;
        }
        double rsq, v1, v2;
        do {
            v1 = 2 * sample01() - 1;
            v2 = 2 * sample01() - 1;
            rsq = v1 * v1 + v2 * v2;
        } while (rsq >= 1 || rsq == 0);
        const double fac = sqrt(-2 * log(rsq) / rsq);
        gauss_ = v1 * fac;
        hasGauss_ = true;
        return v2 * fac;
    }

private:
    bool hasGauss_ = false;
    double gauss_ = 0;
    static constexpr std::uint64_t kA = 0x5DEECE66DULL, kC = 0xBULL, kMask = (std::uint64_t(1) << 48) - 1;
    std::uint64_t state_ = 0;
};

}  // namespace vela::lagrangian
