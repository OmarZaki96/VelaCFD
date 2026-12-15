// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// waveMaker point displacement condition (OpenFOAM's
// waveMakerPointPatchVectorField): moves a patch as a wave paddle, a piston
// or a flap hinged at the bottom (first or second order wavemaker theory,
// Hughes 1993), or a piston stroke that generates a solitary wave, along
// the direction n. The patch may be split into nPaddle paddles along y,
// each phased for oblique waves (waveAngle).
#pragma once

#include <string>
#include <vector>

#include "vela/core/tensor.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::solvers {

class WaveMaker {
public:
    // dict: the patch's entry of pointDisplacement; points: the patch's
    // points at the start; g: gravity; startTime: the case's start time.
    WaveMaker(const io::Dictionary& dict, const std::vector<Vec3>& points, const Vec3& g, double startTime,
              const std::string& where);
    // The displacement of each patch point at time t, from the points'
    // current positions (the flap scales with height).
    std::vector<Vec3> displacement(double t, const std::vector<Vec3>& points);
    // Rewrites the patch entry as OpenFOAM writes it (n normalised,
    // waveAngle in radians, startTime and the defaults filled in).
    void writeEntries(io::Dictionary& dict) const;

private:
    enum class Motion { piston, flap, solitary };
    Motion motion_ = Motion::piston;
    double n_[3] = {0, 0, 0};
    double magG_ = 0;
    double initialDepth_ = 0, wavePeriod_ = 0, waveHeight_ = 0, wavePhase_ = 0, waveAngle_ = 0, startTime_ = 0,
           rampTime_ = 1;
    bool secondOrder_ = false;
    int nPaddle_ = 1;
    double zMinGb_ = 0;
    std::vector<double> xPaddle_, yPaddle_;
    std::vector<int> pointToPaddle_;
};

}  // namespace vela::solvers
