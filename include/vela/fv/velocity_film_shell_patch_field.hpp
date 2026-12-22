// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// OpenFOAM v2412's velocityFilmShell: the gas velocity at a wall carrying a
// thin liquid film (fa::KinematicThinFilm on the finite-area mesh of the
// patch's faces). A mixed condition; once per time step, at its first
// coefficient update, it evolves the film with the gas wall shear
// (-snGrad(U) from the coefficients the step starts with), puts the film
// surface velocity sqrt(2) Uf into the patch values (seen by the explicit
// terms assembled before the next evaluation, as v2412's) and sets
// refValue 0 (zeroWallVelocity, the default) or that velocity, refGradient
// 0, valueFraction 1. The film fields are written with the gas fields.

#include <memory>
#include <vector>

#include "vela/fv/patch_fields.hpp"

namespace vela::fa {
class KinematicThinFilm;
}

namespace vela::fv {

class VelocityFilmShellPatchField : public MixedPatchField<Vec3> {
public:
    VelocityFilmShellPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    ~VelocityFilmShellPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // As OpenFOAM's mixed condition, the snGrad comes from the coefficients
    // (the patch values hold the film velocity between update and
    // evaluation).
    bool snGradFromValue() const override { return false; }
    // The film (built at first use) and, per area face, its face in this
    // patch: a cloud's surface film model couples to the film through them.
    fa::KinematicThinFilm& film();
    const std::vector<label>& areaPatchFaces();

    struct State;

private:
    void construct();
    std::shared_ptr<State> s_;
};

}  // namespace vela::fv
