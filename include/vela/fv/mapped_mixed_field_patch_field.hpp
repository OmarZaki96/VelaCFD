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
//
// With `sampleDatabase true` the values go through the database instead
// (v2412's loose coupling): each update keeps this side's values to send
// and uses what the neighbour sent at the last syncObjects exchange (the
// syncObjects function object, after each time step); until one arrives,
// its own patch-internal values with valueFraction 0.5.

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

// OpenFOAM v2412's compressible::turbulentTemperatureRadCoupledMixed (and
// turbulentTemperatureCoupledBaffleMixed) on a mappedWall whose sampleWorld
// is another world: the temperature coupling of two cases run together
// (waterCooler: compressibleInterFoam beside solidFoam). Each update sends
// this side's patch-internal T, patch T and kappa*deltaCoeffs and sets, from
// the neighbour's (its nearest face to each face centre),
//   valueFraction = KDeltaNbr / (KDeltaNbr + kappa (1 + KDeltaNbr/GREAT) delta),
//   refValue = TcNbr, refGradient = 0.
// kappa comes from the solver (the region's kappaEff, solid kappa). With
// sampleDatabase the values go through syncObjects as for
// mappedMixedField (own values until the first exchange).
class WorldCoupledTemperaturePatchField : public MixedPatchField<scalar> {
public:
    WorldCoupledTemperaturePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                                      const std::string& type);
    ~WorldCoupledTemperaturePatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    std::unique_ptr<State> s_;
};

// True when patch patchi of the case maps to another world (sampleWorld
// set and not this process's world).
bool mapsToOtherWorld(const FvContext& ctx, label patchi);

// The syncObjects exchange: every database coupling of this process swaps
// its kept values with its neighbour world, in the order the conditions
// were created (the same on every world: patch order).
void syncMappedDatabases();

extern template class MappedMixedFieldPatchField<scalar>;
extern template class MappedMixedFieldPatchField<Vec3>;

}  // namespace vela::fv
