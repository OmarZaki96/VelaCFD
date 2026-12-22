// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// A PatchFunction1 entry of a patch condition (OpenFOAM v2412): per-face
// values of nc components (1 scalar, 3 vector, 6 symmTensor) as a function
// of time. Given as uniform / nonuniform / constant values, or as a
// dictionary of type mappedFile: constant/boundaryData/<patch>/<time>/
// <fieldTable> on the sample points of constant/boundaryData/<patch>/
// <points>, mapped to the face centres (planarInterpolation or nearest)
// and interpolated linearly between the sample times around t (the last
// one held after it), optionally rescaled to the stored average
// (setAverage).

#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::fv {

class FvContext;

class PatchFunction1Values {
public:
    // `where` names the condition in messages; `type` the condition type
    // for refusals.
    PatchFunction1Values(const FvContext& ctx, label patchi, const io::Dictionary& d, const std::string& key, int nc,
                         const std::string& type, const std::string& where);
    ~PatchFunction1Values();
    PatchFunction1Values(const PatchFunction1Values&) = delete;
    PatchFunction1Values& operator=(const PatchFunction1Values&) = delete;

    // n*nc values at time t.
    std::vector<double> value(double t);
    int nComponents() const { return nc_; }

private:
    struct Table;
    int nc_;
    std::vector<double> constant_;
    std::unique_ptr<Table> table_;
};

}  // namespace vela::fv
