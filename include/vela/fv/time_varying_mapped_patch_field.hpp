// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// timeVaryingMappedFixedValue: a fixed value read from
// constant/boundaryData/<patch>/<time>/<field>, given on the sample points
// of constant/boundaryData/<patch>/points, mapped to the face centres
// (OpenFOAM v1912's planarInterpolation or nearest) and interpolated
// linearly between the sample times around the current time (the last one
// held after it). setAverage rescales the values to the area-weighted mean
// stored after each sample list; offset adds a Function1 of time.

#include <memory>

#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

template <class T>
class TimeVaryingMappedPatchField : public MixedPatchField<T> {
public:
    TimeVaryingMappedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~TimeVaryingMappedPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    void apply(double t);
    std::unique_ptr<State> s_;
};

extern template class TimeVaryingMappedPatchField<scalar>;
extern template class TimeVaryingMappedPatchField<Vec3>;

}  // namespace vela::fv
