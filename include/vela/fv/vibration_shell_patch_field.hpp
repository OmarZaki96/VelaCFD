// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's vibrationShell: the acoustic pressure at a wall that
// carries a vibrating plate (regionFaModels KirchhoffShell on the wall's
// finite-area mesh). Each coefficient update evolves the plate (as
// OpenFOAM: once per update, so once per pressure matrix) and sets the
// gradient rho*a (rho from transportProperties, a the plate acceleration on
// the area faces, 0 elsewhere) with valueFraction 0. Read as mixed with
// refValue = value and valueFraction 1 unless refValue, refGradient and
// valueFraction are all given.
#pragma once

#include <memory>

#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

class VibrationShellPatchField : public MixedPatchField<scalar> {
public:
    VibrationShellPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    ~VibrationShellPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // As OpenFOAM's mixed condition, the snGrad comes from the coefficients.
    bool snGradFromValue() const override { return false; }

    struct State;

private:
    void construct();
    std::shared_ptr<State> s_;
};

}  // namespace vela::fv
