// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// One-dimensional thermal baffles in a fluid region
// (compressible::thermalBaffle1D<hConstSolidThermoPhysics>): a pair of
// patches made by createBaffles, the two faces of a thin solid sheet of
// given thickness and constant conductivity, with an optional heat flux qs
// released in the sheet. Each side is a mixed temperature condition:
//   refValue = Tw(other side) + qs/(2 KDs), refGrad = 0,
//   valueFraction = KDs/(KDs + KDelta),
// with KDs = kappa_solid/thickness and KDelta = kappaEff*deltaCoeffs of the
// fluid side (kappa + Cp alphat). The patches are updated in patch order
// before the energy equation is assembled, each side seeing the other's
// latest face temperature (as OpenFOAM, where the energy condition
// evaluates T patch by patch). Behaviour derived by experiment against
// OpenFOAM v1912.
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class ThermalBaffles1D {
public:
    // The baffles among T's patches, or null when there are none.
    static std::unique_ptr<ThermalBaffles1D> New(const fv::FvContext& ctx, const io::Case& c,
                                                 thermo::FluidThermo& thermo, std::ostream& log);
    ThermalBaffles1D(const fv::FvContext& ctx, const io::Case& c, thermo::FluidThermo& thermo);

    // Sets the mixed coefficients of every baffle patch (and its face
    // temperatures) from the current fields. `alphat`: the turbulent
    // thermal diffusivity, null for laminar flow.
    void update(const fv::volScalarField* alphat);

    // Type name of the condition.
    static bool isBaffleType(const std::string& type);

    struct Side {
        label patch = -1;
        label nbrPatch = -1;
        Array<label> nbrFace;  // mesh face of the other side, per face
        Array<scalar> KDs;     // kappa_solid/thickness, per face
        Array<scalar> halfQs;  // qs/(2 KDs), per face
    };

private:
    const fv::FvContext& ctx_;
    thermo::FluidThermo& thermo_;
    std::vector<Side> sides_;
    Array<scalar> kappaB_;
};

}  // namespace vela::solvers
