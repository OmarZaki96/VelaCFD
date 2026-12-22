// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// OpenFOAM v2412's compressible::thermalShell: the gas temperature at a
// wall carrying a thin conducting shell (fa::ThermalShell on the
// finite-area mesh of the wall faces). A fixed value (mixed with
// valueFraction 1 here); every coefficient update of a new time step
// evolves the patch's own shell model, as v2412 does once per patch, and
// sets the patch values to the shell temperature of its faces. Each patch
// entry builds its own model on the same area mesh (a "ceiling.*" entry
// over two patches evolves two shells); they share the case's faOptions.
// The first patch's shell is written with the gas fields (v2412 registers
// only the first model's fields).

#include <memory>

#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

class ThermalShellPatchField : public MixedPatchField<scalar> {
public:
    ThermalShellPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    ~ThermalShellPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    void construct();
    std::shared_ptr<State> s_;
};

}  // namespace vela::fv
