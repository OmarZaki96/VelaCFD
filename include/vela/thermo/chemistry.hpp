// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Finite-rate chemistry (OpenFOAM v1912 StandardChemistryModel with the
// laminar combustion model): per cell, the molar concentrations c = rho Y/W
// are integrated over the time step with a chemistry solver, and the
// reaction rates are RR_i = (c_i - c0_i) W_i / deltaT. The heat release is
// Qdot = -sum_i Hc_i RR_i (Hc: the enthalpy of formation per unit mass).
//
// Supported: irreversibleArrheniusReaction, and the EulerImplicit solver
// (linearised implicit Euler sub-steps with OpenFOAM's time-step estimate).
// Each cell is one GPU thread.

#include <memory>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/io/case.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::fv {
class FvContext;
}

namespace vela::thermo {

// Limits of the per-thread work arrays.
constexpr int kMaxChemSpecies = 32;
constexpr int kMaxReactionTerms = 6;

struct ReactionTerm {
    int index = -1;
    scalar stoich = 1;
    scalar exponent = 1;
};

// One reaction: lhs = rhs, forward rate A T^beta exp(-Ta/T).
struct ReactionData {
    int nl = 0, nr = 0;
    ReactionTerm lhs[kMaxReactionTerms];
    ReactionTerm rhs[kMaxReactionTerms];
    scalar A = 0, beta = 0, Ta = 0;
};

// constant/chemistryProperties.
struct ChemistrySettings {
    bool on = false;
    std::string solver;  // EulerImplicit
    scalar deltaTChemIni = 0;
    scalar deltaTChemMax = scalar(1e15);  // OpenFOAM GREAT
    scalar Treact = 0;
    scalar cTauChem = 1;
    bool eqRateLimiter = false;
};

// Reads constant/chemistryProperties and combustionProperties; refuses
// what is not implemented. on = false when the chemistry is off or the
// combustion model is none or inactive.
ChemistrySettings readChemistrySettings(const io::Case& c);

// Parses the reactions of a foamChemistryFile (its "reactions" dictionary)
// against the species list; refuses unsupported reaction types.
std::vector<ReactionData> readReactions(const io::Dictionary& chemistryFile, const std::vector<std::string>& species);

class Chemistry {
public:
    Chemistry(const fv::FvContext& ctx, const FluidThermo& thermo, const ChemistrySettings& settings);

    // Integrates the chemistry over deltaT in every cell (OpenFOAM
    // StandardChemistryModel::solve): rho = psi p, T, p and Y from the
    // thermo. Fills the reaction rates.
    void solve(scalar deltaT);
    // Reaction rate of specie i [kg/m^3/s], one value per cell.
    const scalar* RR(label i) const { return RR_.data() + static_cast<std::size_t>(i) * nCells_; }
    // Qdot = -sum_i Hc_i RR_i [W/m^3], per cell.
    void Qdot(scalar* out) const;
    label nReactions() const { return static_cast<label>(reactions_.size()); }

private:
    const fv::FvContext& ctx_;
    const FluidThermo& thermo_;
    ChemistrySettings settings_;
    label nCells_ = 0;
    int nSpecie_ = 0;
    Array<ReactionData> reactions_;
    Array<scalar> deltaTChem_;
    Array<scalar> RR_;
    Array<scalar> Hc_;
};

}  // namespace vela::thermo
