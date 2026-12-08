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

namespace vela::lagrangian {

class CloudRandom {
public:
    explicit CloudRandom(std::uint32_t seed = 0) { reset(seed); }
    void reset(std::uint32_t seed) { state_ = ((static_cast<std::uint64_t>(seed) << 16) | 0x330EULL) & kMask; }

    std::uint32_t next31() {
        state_ = (kA * state_ + kC) & kMask;
        return static_cast<std::uint32_t>(state_ >> 17);
    }
    // Random::sample01<scalar>() (Random::scalar01).
    double sample01() {
        constexpr double r = 2147483648.0;  // 2^31: max() - min() + 1
        double sum = 0, tmp = 1;
        for (int k = 0; k < 2; ++k) {
            sum += static_cast<double>(next31()) * tmp;
            tmp *= r;
        }
        double v = sum / tmp;
        if (v >= 1) v = std::nextafter(1.0, 0.0);
        return v * (1.0 - 0.0) + 0.0;
    }

private:
    static constexpr std::uint64_t kA = 0x5DEECE66DULL, kC = 0xBULL, kMask = (std::uint64_t(1) << 48) - 1;
    std::uint64_t state_ = 0;
};

}  // namespace vela::lagrangian
