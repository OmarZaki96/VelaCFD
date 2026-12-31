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
//
// An area mesh over several patches: as v2412, every velocityFilmShell
// patch builds its own film over the whole area mesh, evolved with
// -snGrad(U) of all those patches; its patch takes that film's surface
// velocity. Only the first patch's film is registered (OpenFOAM refuses
// the others' registration under the same name): clouds, setTimeStepFaRegion
// and the written film fields see that one.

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
    // Per area face, its face in this patch (-1: another patch's face).
    const std::vector<label>& areaPatchFaces();
    // Whether this patch's film is the registered one (see above).
    bool registeredFilm();
    // Evolves the film once in this time step without touching the patch
    // (OpenFOAM v2606 with PIMPLE solvePrimaryRegion false evolves the
    // finite-area models directly; no boundary condition is updated).
    void evolveFilm(const Vec3* internal);

    struct State;

private:
    void construct();
    void evolveFilmOnce(const Vec3* internal);
    std::shared_ptr<State> s_;
};

}  // namespace vela::fv
