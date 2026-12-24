// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// OpenFOAM 13's (Foundation) wave library: the wave models Airy, Stokes2,
// Stokes5 and solitary, superposed by constant/waveProperties (origin,
// direction, waves, UMean, scale, crossScale, heightAboveWave). Evaluated
// on the host, operation for operation as OpenFOAM 13 does, so setWaves
// and the wave boundary conditions agree with it to the last bit.
//
// (OpenFOAM v1912's waveModels, a different library, are in wave_models.hpp.)

#include <memory>
#include <ostream>
#include <string>
#include <vector>

namespace vela::io {
class Dictionary;
}

namespace vela::fv::waves13 {

struct P3 {
    double x = 0, y = 0, z = 0;
};

class WaveModel;

class WaveSuperposition {
public:
    // `props`: constant/waveProperties. `g`: the gravity vector. Each wave
    // model logs its "waveModel: <type>: period = ..., length = ..." line
    // on `log` with `precision` significant digits, as OpenFOAM 13 does on
    // construction.
    WaveSuperposition(const io::Dictionary& props, const P3& g, std::ostream& log, int precision);
    ~WaveSuperposition();

    // Height above the wave surface of each point at time t.
    std::vector<double> height(double t, const std::vector<P3>& p) const;
    // Velocity of the liquid below / the gas above the surface.
    std::vector<P3> ULiquid(double t, const std::vector<P3>& p) const;
    std::vector<P3> UGas(double t, const std::vector<P3>& p) const;
    // The largest wave speed: |max celerity + direction & UMean(t)|
    // (waveForcing's lambdaCoeff).
    double maxWaveSpeed(double t) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::fv::waves13
