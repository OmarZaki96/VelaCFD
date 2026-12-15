// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// dnsFoam (OpenFOAM v1912): direct numerical simulation of isotropic
// turbulence in a periodic box, driven by a random force in wave-number
// space (an Ornstein-Uhlenbeck process on a shell of wave numbers).
#pragma once

#include <array>
#include <complex>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

// The random number generator of OpenFOAM's Random class: the drand48
// linear congruential engine, seeded as srand48 does, returning the upper
// 31 bits, with std::uniform_real_distribution for uniform samples and the
// polar (Marsaglia) method for Gaussian samples (one cached per pair).
class DnsRandom {
public:
    using result_type = std::uint32_t;
    explicit DnsRandom(std::uint32_t seed = 123456);
    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return 0x7FFFFFFF; }
    result_type operator()() { return static_cast<result_type>(engine_() >> 17); }
    double scalar01() { return uniform01_(*this); }
    double gaussNormal();

private:
    std::linear_congruential_engine<std::uint64_t, 0x5DEECE66DULL, 0xBULL, (std::uint64_t(1) << 48)> engine_;
    std::uniform_real_distribution<double> uniform01_;
    bool hasGauss_ = false;
    double gauss_ = 0;
};

// The wave-number mesh of a structured box (OpenFOAM's Kmesh): nn cells per
// direction, side lengths l and the wave vector of every linear index
// k + j nn2 + i nn1 nn2 (the cell order of the mesh).
struct WaveNumberMesh {
    std::array<int, 3> nn{};
    Vec3 l{};
    std::vector<Vec3> K;
    scalar kmax = 0;
};

class DnsSolver : public IcoSolver {
public:
    DnsSolver(const std::string& caseDir, std::ostream& log);

    // Builds the forcing of the time step (once per step) and adds it.
    void addMomentumResistance(fv::fvVectorMatrix& UEqn) override;
    // Writes graphs/<time>/Ek.xy (the energy spectrum) with the fields.
    void extraWriteData(std::vector<io::FieldData>& data) const override;

    using cvec = std::array<std::complex<double>, 3>;

private:
    cvec weinerProcess();
    void advanceForcing();  // UOprocess::newField
    void logGlobalProperties(const std::vector<Vec3>& force);

    WaveNumberMesh K_;
    DnsRandom random_;
    scalar alpha_ = 0, sigma_ = 0, kUpper_ = 0, kLower_ = 0, scale_ = 0;
    scalar deltaT_ = 0, rootDeltaT_ = 0;
    std::vector<cvec> uo_;
    Array<Vec3> force_;
    long long forceTimeIndex_ = -1;
};

// Discrete Fourier transform of a field on the nn box (linear index as in
// WaveNumberMesh), unnormalised; sign -1 forward, +1 reverse. The reverse
// transform shifts the zero wave number to the corner first, the forward
// one shifts it back to the centre afterwards (OpenFOAM's fft::transform).
void dnsTransform(std::vector<std::complex<double>>& f, const std::array<int, 3>& nn, int sign);

// OpenFOAM 13's fft::transform (the Numerical Recipes radix-2 algorithm,
// power-of-2 sizes only): isign +1 forward, -1 reverse. The reverse
// transform shifts the zero wave number to the corner first, the forward
// one shifts it back afterwards, and both scale by 1/sqrt(N). Same
// arithmetic as OpenFOAM 13, so its results match to the last bit.
void foundationFft(std::vector<std::complex<double>>& f, const std::array<int, 3>& nn, int isign);

// Kmesh of a box mesh from its points and cell centres (refuses meshes that
// are not a box of uniform hexahedra).
WaveNumberMesh makeWaveNumbers(const std::vector<Vec3>& points, const std::vector<Vec3>& centres);

// calcEk(U, K) written as <dir>/Ek.xy (graphFormat raw); foundation: OpenFOAM
// 13's writeEk (its transform and raw set-writer layout).
void writeEnergySpectrum(const std::vector<Vec3>& U, const WaveNumberMesh& K, const std::string& dir, int precision,
                         bool foundation = false);

}  // namespace vela::solvers
