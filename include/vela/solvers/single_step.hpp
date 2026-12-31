// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The single-step combustion models EDM (eddyDissipationDiffusionModel),
// infinitelyFastChemistry and diffusion of a mixture with one reaction:
// OpenFOAM v1912 to v2606's singleStepReactingMixture and
// singleStepCombustion, OpenFOAM 13 and 14's singleStepCombustion.
// Used by the fire solver and the reacting solvers.
#pragma once

#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/schemes.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

// singleStepReactingMixture's reaction data (v1912 calculateqFuel,
// massAndAirStoichRatios, calculateMaxProducts) and the singleStepCombustion
// models built on it.
struct SingleStepReaction {
    label fuel = -1, O2 = -1, inert = -1;
    // Stoichiometric coefficients per kg of fuel (negative: reactants).
    std::vector<scalar> stoich;
    // Maximum product mass fractions; -1 for products, 1 otherwise.
    std::vector<scalar> Yprod0;
    std::vector<int> specieProd;
    // The species of the reaction's sides (fres).
    std::vector<label> lhs, rhs;
    scalar s = 0, stoicRatio = 0, qFuel = 0;
    // Molar weight per specie.
    std::vector<double> W;
    // The reaction's own (molar) coefficients of its right side.
    std::vector<double> rhsMolar;
};

class SingleStepCombustion {
public:
    enum class Model { EDM, infinitelyFast, diffusion, FSD };
    // The models correct() computes (FSD: FireSolver's).
    static bool supports(const std::string& name) {
        return name == "EDM" || name == "infinitelyFastChemistry" || name == "diffusion";
    }

    SingleStepCombustion(const fv::FvContext& ctx, const thermo::FluidThermo& thermo);
    // `active`, `semiImplicit` and the coefficients of combustionProperties;
    // returns the coefficients' dictionary (<model>Coeffs or `d` itself).
    const io::Dictionary* read(const io::Dictionary& d, const std::string& name,
                               const models::IncompressibleMomentumTransport* turbulence);
    // wFuel of the fields as they are. rho: the solver's; rhoMu: the density
    // of muEff = mu + rhoMu nut (diffusion).
    void correct(const fv::volScalarField& rho, const fv::volScalarField& rhoMu,
                 models::IncompressibleMomentumTransport* turbulence, const fv::FvSchemes& schemes, scalar deltaT);
    void fresCorrect();
    // eqn == R(Y).
    void addRate(fv::fvScalarMatrix& eqn, label specie) const;
    // -qFuel (R(YFuel) & YFuel) with YFuel as it is.
    void Qdot(scalar* q) const;
    // The solver's field: the cells, and on the boundary the owner cell's value
    // (OpenFOAM's R(YFuel) & YFuel is extrapolated), coupled faces their
    // neighbour's; zero on the boundary with active zones.
    void Qdot(fv::volScalarField& q) const;

    SingleStepReaction reaction;
    Model model = Model::EDM;
    bool active = true, semiImplicit = false;
    Array<scalar> wFuel;     // fuel consumption rate [kg/m3/s]
    Array<scalar> zoneMask;  // zoneCombustion: 1 in the zones (empty: everywhere)

private:
    const fv::FvContext& ctx_;
    const thermo::FluidThermo& thermo_;
    label oxidant_ = -1;  // diffusion: the oxidant specie (-1: absent)
    scalar C_ = 1, CEDC_ = 4, Cd_ = 4;
    std::vector<Array<scalar>> fres_;
};

}  // namespace vela::solvers
