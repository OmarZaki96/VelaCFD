// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// OpenFOAM v2412's mappedMixedField condition between two simulation
// worlds (`sampleWorld`): processes started together with
// `mpirun -app` (each `vela -case <dir> -world <name>`), coupled through a
// patch of each case. Each update the two sides swap their patch-internal
// values and delta coefficients, interpolate the neighbour's onto their own
// faces with face-area-weighted AMI weights, and set
//   refValue = neighbour value, refGradient = 0,
//   valueFraction = nbrDelta / (nbrDelta + myDelta),
// so both sides agree on the interface value and flux.

#include <memory>

#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

template <class T>
class MappedMixedFieldPatchField : public MixedPatchField<T> {
public:
    MappedMixedFieldPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~MappedMixedFieldPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    void connect();
    std::unique_ptr<State> s_;
};

extern template class MappedMixedFieldPatchField<scalar>;
extern template class MappedMixedFieldPatchField<Vec3>;

}  // namespace vela::fv
