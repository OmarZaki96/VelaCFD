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
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/thermo/liquid_properties.hpp"

namespace vela::lagrangian {

enum class CloudKind : int {
    kinematic = 0,
    reacting = 1,            // ReactingCloud (sprayFoam's parcels): one phase
    reactingMultiphase = 2,  // ReactingMultiphaseCloud (reactingParcelFoam)
    thermo = 3,              // ThermoCloud (coalChemistryFoam's limestone)
    heterogeneous = 4,       // ReactingHeterogeneousCloud (reactingHeterogenousParcelFoam)
};

// solidProperties of the carrier thermo's solids (SLGThermo): rho, Cp,
// kappa, Hf, emissivity, W. Built-in defaults for C, ash and CaCO3; a
// dictionary entry overrides them (v1912 reads "Hf_", so Hf keeps its
// default).
constexpr int kMaxSolids = 8;
struct SolidProps {
    double rho = 0, Cp = 0, kappa = 0, Hf = 0, emissivity = 0, W = 0;
};

// Devolatilisation (constantRateDevolatilisation) and surface reaction
// (COxidationKineticDiffusionLimitedRate) of ReactingMultiphase parcels.
constexpr int kMaxVolatiles = 8;
struct CoalSettings {
    int devol = 0;  // 0 none, 1 constantRate
    // OpenFOAM 13/14: with devolatilisationModel none the parcels burn at
    // once (calcDevolatilisation sets canCombust 1 for NoDevolatilisation);
    // the ESI versions return early instead, so the parcels never burn.
    bool noDevolBurns = false;
    double TDevol = 0, LDevol = 0, residualCoeff = 0;
    int nVolatile = 0;
    int volatileGas[kMaxVolatiles] = {};  // local gas component
    double A0[kMaxVolatiles] = {}, YVolatile0[kMaxVolatiles] = {};
    int surface = 0;  // 0 none, 1 COxidationKineticDiffusionLimitedRate
    double hRetentionCoeff = 0, Sb = 0, C1 = 0, C2 = 0, E = 0;
    int CsLocal = -1, O2 = -1, CO2 = -1;  // solid C; carrier O2, CO2
    double WC = 0, WO2 = 0, HcCO2 = 0;      // set with the carrier species
};

// Heterogeneous reaction of ReactingHeterogeneous parcels
// (MUCSheterogeneousRate): nuFuel fuel(s) + nuOx O2 -> nuProd product(s),
// with nF progress variables per parcel.
struct HeterogeneousSettings {
    int model = 0;  // 0 none, 1 MUCSheterogeneousRate
    int nF = 1;
    double hRetentionCoeff = 0;
    double D12 = 0, epsilon = 0, gamma = 0, sigma = 0, E = 0, A = 0, Aeff = 0, Ea = 0;
    double nuFuel = 0, nuOx = 0, nuProd = 0;
    int fuel = -1, prod = -1;  // local solid ids
    int O2 = -1;               // carrier O2
    double WO2 = 0;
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
    // OpenFOAM 13 thermoCloud: the parcels' Cp after each step (negative:
    // Cp kept, v1912).
    double thermoCp13 = -1;
    // ... for a liquid phase 0: the carrier liquids' Cp(p, T0) at these
    // mass fractions (one per carrier liquid; empty: unused).
    std::vector<double> thermoLiquidY13;
    bool constantVolume = false;
    // volumeUpdateMethod updateRhoAndVol (OpenFOAM v2412).
    bool updateRhoAndVol = false;
    int integT = 0;  // integrationSchemes T: 0 Euler, 1 analytical
    // heatTransferModel
    bool heatTransfer = false, bird = false;
    RanzMarshallNu ranzMarshall;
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
    // TAB (breakup 2): the oscillation equation's constants (TABCoeffs
    // Comega, Cmu, 2 WeCrit) and the SMD method (1 or 2).
    double TABComega = 8, TABCmu = 5, TABtwoWeCrit = 12;
    int smdMethod = 2;
    // ETAB (breakup 3; the TAB equation with the constants above) and
    // PilchErdman (breakup 4) coefficients; ETABAWe = (k2/k1 sqrt(WeT) - 1)/WeT^4.
    double ETABk1 = 0.2, ETABk2 = 0.2, ETABWeTransition = 100, ETABAWe = 0;
    double PEB1 = 0.375, PEB2 = 0.2274;
    // ReitzKHRT (breakup 5; creates child parcels) coefficients.
    double KHB0 = 0.61, KHB1 = 40, KHCtau = 1, KHCRT = 0.1, KHmsLimit = 0.03, KHWeberLimit = 6;
    // SHF (breakup 6; creates child parcels): the SHFCoeffs entries in
    // the order of kSHFKeys (reacting_settings.cpp), all required.
    double SHF[29] = {};
    // atomizationModel: none (0), blobsSheetAtomization (1: B, angle) or
    // LISA (2: Cl, cTau, lisaExp, the normalised
    // injectorDirection, SMD method 1 or 2). Parcels start with liquidCore 1.
    int atomization = 0;
    double BSB = 0, BSangle = 0;
    double LISACl = 0, LISAcTau = 0, LISAExp = 0, LISADir[3] = {0, 0, 0};
    int LISASmd = 2;
    // Cloud radiation (subModels radiation on): constantProperties epsilon0
    // and f0.
    bool radiation = false;
    double epsilon0 = 0, f0 = 0;
    // The carrier thermo's solids (thermophysicalProperties solids, in
    // their order; the solid phase is reordered to it).
    std::vector<std::string> solidNames;
    std::vector<SolidProps> solids;
    CoalSettings coal;
    HeterogeneousSettings hetero;
    // Per parcel mass fractions: reacting: the phase's components;
    // multiphase: 3 phase fractions, then the gas, liquid and solid
    // components; heterogeneous: as multiphase, then the nF progress
    // variables F.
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

// Maps the composition and the active liquids onto the carrier species;
// `props` (the carrier species' thermo) gives the surface reaction its
// molecular weights and heat of formation.
void mapCarrierSpecies(ReactingSettings& s, const std::vector<std::string>& carrierSpecies, const std::string& rel,
                       const std::vector<thermo::ThermoProperties>* props = nullptr);

}  // namespace vela::lagrangian
