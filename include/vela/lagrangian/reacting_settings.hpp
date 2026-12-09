// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Settings of thermo / reacting clouds (OpenFOAM v1912 ThermoCloud,
// ReactingCloud and ReactingMultiphaseCloud), read from the cloud's
// properties file: the thermo constant properties, the composition model,
// the heat transfer and phase change models and the temperature
// integration scheme.

#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/lagrangian/thermo_parcel.hpp"
#include "vela/thermo/liquid_properties.hpp"

namespace vela::lagrangian {

enum class CloudKind : int {
    kinematic = 0,
    reacting = 1,            // ReactingCloud (sprayFoam's parcels): one phase
    reactingMultiphase = 2,  // ReactingMultiphaseCloud (reactingParcelFoam)
};

// One phase of the composition model (phases list entry).
struct CompositionPhase {
    int type = 1;  // 0 gas, 1 liquid, 2 solid
    std::vector<std::string> names;
    std::vector<double> Y0;
    std::vector<int> carrierIds;  // carrier specie of each component (-1: none)
    std::string stateLabel() const { return type == 0 ? "(g)" : type == 1 ? "(l)" : "(s)"; }
};

struct ReactingSettings {
    CloudKind kind = CloudKind::kinematic;
    // constantProperties
    double T0 = 0, Cp0 = 0, TMin = 200, TMax = 5000, pMin = 1000, minParcelMass = 1e-15;
    bool constantVolume = false;
    int integT = 0;  // integrationSchemes T: 0 Euler, 1 analytical
    // heatTransferModel
    bool heatTransfer = false, bird = false;
    // compositionModel: singlePhaseMixture (reacting) or
    // singleMixtureFraction (multiphase: gas, liquid, solid phases)
    std::vector<CompositionPhase> phases;
    int idGas = -1, idLiquid = -1, idSolid = -1;
    std::vector<double> YMixture0;  // per phase
    // The liquids of the carrier thermo (thermophysicalProperties liquids).
    thermo::LiquidMixture liquids;
    // phaseChangeModel
    PhaseChangeSettings phaseChange;
    // Source term schemes (rho, Yi, h): explicit or semiImplicit, coefficient.
    bool hSemiImplicit = false;
    double hCoeff = 1, rhoCoeff = 1, YiCoeff = 1;
    // SprayCloud (sprayFoam): atomizationModel none; breakupModel none (0)
    // or ReitzDiwakar (1) with its coefficients; y0 and yDot0 of the
    // breakup model's coefficients.
    bool spray = false;
    int breakup = 0;
    double y0 = 0, yDot0 = 0;
    double Cbag = 6, Cb = 0.785, Cstrip = 0.5, Cs = 10;
    // Per parcel mass fractions: reacting: the phase's components;
    // multiphase: 3 phase fractions, then the gas, liquid and solid
    // components.
    int nY() const;
    // Offsets into a parcel's Y of the components of phase k (multiphase).
    int phaseOffset(int k) const;
};

// Reads the reacting part of the cloud properties `dict` (`rel` names the
// file in messages); `thermoDict` is the carrier's thermophysicalProperties
// (its liquids sub-dictionary). Refuses unsupported models.
// spray: a SprayCloud (atomization and breakup models).
ReactingSettings readReactingSettings(CloudKind kind, const io::Dictionary& dict, const io::Dictionary& thermoDict,
                                      const std::string& rel, bool spray = false);

// Maps the composition and the active liquids onto the carrier species.
void mapCarrierSpecies(ReactingSettings& s, const std::vector<std::string>& carrierSpecies, const std::string& rel);

}  // namespace vela::lagrangian
