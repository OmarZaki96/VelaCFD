// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's cyclicACMI `scale`: a PatchFunction1 of time that scales
// the overlap mask of a cyclicACMI pair (opening or closing the coupling).
// At each new time index the masks become clamp(scale(t)*mask, tol,
// 1 - tol), the coupled faces get raw area * mask and their nonOverlapPatch
// faces raw area * (1 - mask), and the cells next to them get their volumes
// and centres again (cyclicACMIPolyPatch::updateAreas). The interpolation
// weights and delta coefficients are kept, as in OpenFOAM.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela {
class FvMesh;
struct PolyMesh;
}  // namespace vela

namespace vela::fv {

class AcmiScaling {
public:
    // The cyclicACMI pairs of `poly` whose owner patch has a `scale`; none:
    // active() is false.
    AcmiScaling(FvMesh& mesh, const PolyMesh& poly);
    ~AcmiScaling();
    AcmiScaling(const AcmiScaling&) = delete;
    AcmiScaling& operator=(const AcmiScaling&) = delete;
    bool active() const;
    // Rescales for time t if timeIndex differs from the last update's.
    void update(double t, double deltaT, double deltaT0, long long timeIndex, const std::string& timeName);

    struct Impl;

private:
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::fv
