// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Finite-rate chemistry (OpenFOAM v1912 StandardChemistryModel with the
// laminar combustion model): per cell, the molar concentrations c = rho Y/W
// are integrated over the time step with a chemistry solver, and the
// reaction rates are RR_i = (c_i - c0_i) W_i / deltaT. The heat release is
// Qdot = -sum_i Hc_i RR_i (Hc: the enthalpy of formation per unit mass).
//
// Reactions: (ir)reversible and non-equilibrium reversible Arrhenius,
// third-body Arrhenius, LandauTeller, Janev, powerSeries and
// LangmuirHinshelwood (CO/C3H6/NO inhibited catalytic oxidation) rates, and
// Lindemann / Troe / SRI fall-off and chemically activated rates; the
// reverse rate is kf/Kc with Kc from the janaf Gibbs energy of the reaction
// (non-equilibrium reversible reactions give their own). Solvers: EulerImplicit
// (linearised implicit Euler sub-steps with OpenFOAM's time-step estimate)
// and ode (seulex or Rosenbrock34 on the concentrations, the temperature
// and the pressure, with OpenFOAM's Jacobian). Each cell is one GPU thread,
// with its work arrays in a global scratch buffer.

#include <functional>
#include <limits>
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

// Limit of the species on one side of a reaction.
constexpr int kMaxReactionTerms = 6;

struct ReactionTerm {
    int index = -1;
    scalar stoich = 1;
    scalar exponent = 1;
};

struct ArrheniusCoeffs {
    scalar A = 0, beta = 0, Ta = 0;
};

// One reaction: lhs = rhs. Forward rate: Arrhenius k (A T^beta
// exp(-Ta/T)); thirdBody: M k with M = sum_i eff_i c_i; fall-off: kInf
// Pr/(1 + Pr) F with Pr = k0 M/kInf (k = kInf). Reversible reactions have
// kr = kf/max(Kc, 1e-6), Kc from the reaction thermo (rhs minus lhs,
// OpenFOAM's specie/janaf operator==).
struct ReactionData {
    // Infinite: infiniteReaction (singleStepReactingMixture's combustion
    // models only; the chemistry solvers refuse it).
    // Rates: k (Arrhenius coefficients) with `x` for LandauTeller (B, C),
    // Janev (b0..b8) and powerSeries (coeffs). Fall-off and chemically
    // activated rates: k0 and kInf (k) with the Lindemann, Troe (alpha,
    // Tsss, Ts, Tss) or SRI (x: a, b, c, d, e) broadening function.
    // LangmuirHinshelwood: the five (A, Ta) pairs as k (pair 0), x[0..3]
    // (A1..A4) and x[4..7] (Ta1..Ta4), and the indices of CO, C3H6 and NO
    // in lh.
    enum Rate : int {
        Arrhenius = 0,
        ThirdBody = 1,
        Lindemann = 2,
        Troe = 3,
        Infinite = 4,
        SRI = 5,
        ChemActLindemann = 6,
        ChemActTroe = 7,
        ChemActSRI = 8,
        LandauTeller = 9,
        Janev = 10,
        PowerSeries = 11,
        LangmuirHinshelwood = 12
    };
    int nl = 0, nr = 0;
    ReactionTerm lhs[kMaxReactionTerms];
    ReactionTerm rhs[kMaxReactionTerms];
    int rate = Arrhenius;
    int reversible = 0;
    int eff = -1;  // offset of the third-body efficiencies (nSpecie values)
    ArrheniusCoeffs k, k0;
    scalar alpha = 0, Tsss = 0, Ts = 0, Tss = 0;  // Troe
    scalar x[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    int lh[3] = {-1, -1, -1};
    // nonEquilibriumReversible: the reverse rate has its own coefficients
    // (same rate type) instead of kf/Kc; a third-body reverse rate has its
    // own efficiencies at effRev.
    int nonEquilibrium = 0;
    int effRev = -1;
    // phaseSurfaceArrhenius (OpenFOAM 13 multiphaseEuler): kf times the
    // surface area per unit volume of Mechanism::surfacePhases[surface].
    int surface = -1;
    ArrheniusCoeffs kRev;
    scalar xRev[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    // Reaction thermo: mass Y, molecular weight W, janaf coefficients.
    scalar Y = 0, W = 0, Tcommon = 0;
    scalar lo[7] = {0, 0, 0, 0, 0, 0, 0};
    scalar hi[7] = {0, 0, 0, 0, 0, 0, 0};
    // OpenFOAM 13: the rates are evaluated at the temperature clipped to
    // [TlowR, ThighR] (the reaction's Tlow/Thigh, else the reactions file's).
    scalar TlowR = 0, ThighR = scalar(1) / std::numeric_limits<scalar>::epsilon();
};

// The parsed mechanism: the reactions and the third-body efficiencies.
struct Mechanism {
    std::vector<ReactionData> reactions;
    std::vector<scalar> efficiencies;
    // OpenFOAM 13 multiphaseEuler phaseSurfaceArrhenius reactions: the phases
    // whose surface area per unit volume scales them (ReactionData::surface
    // indexes this list).
    std::vector<std::string> surfacePhases;
};

// constant/chemistryProperties.
// DAC's automatic set of starting species (Liang, Stevens and Farrell, Proc.
// Combust. Inst. 32, 527, 2009, and the progress equivalence ratio of their
// later work): CO and HO2 while the cell can still release heat, CO2 and H2O
// once it is burnt (phi < phiTol), and NO above the temperature TNOx.
struct AutoSis {
    bool on = false;
    scalar phiTol = 0, TNOx = 0;
    scalar z = 0;  // oxygen atoms per carbon atom in the fuel
    int CO = -1, HO2 = -1, CO2 = -1, H2O = -1, NO = -1;
};

struct ChemistrySettings {
    bool on = false;
    // combustionProperties: laminar, PaSR or EDC ("" with no combustion).
    std::string combustionModel;
    // PaSR or EDC with `active false`: OpenFOAM v1912 still builds the model,
    // which writes its kappa field (zero), with no reaction.
    std::string inactiveCombustionModel;
    scalar Cmix = 0;  // PaSR
    // laminar/PaSR coeffs maxIntegrationTime (local time stepping only; <0:
    // absent).
    double maxIntegrationTime = -1;
    // EDC: version index (v1981, v1996, v2005, v2016) and coefficients.
    int edcVersion = 2;
    bool outerCorrect = true;  // OpenFOAM 13/14: false, once per time step
    scalar C1 = 0, C2 = 0, Cgamma = 0, Ctau = 0, exp1 = 0, exp2 = 0;
    // diffusionMulticomponent: per reaction the fuel and oxidant species,
    // Ci, YoxStream, YfStream, sigma, oxidantRes and ftCorr (empty: v1912's
    // defaults 1, 0.23, 1, 0.02, -, 0), and the relaxation alpha.
    std::vector<std::string> dmcFuels, dmcOxidants;
    std::vector<scalar> dmcCi, dmcYoxStream, dmcYfStream, dmcSigma, dmcOxidantRes, dmcFtCorr;
    scalar dmcAlpha = 1;
    std::string solver;     // EulerImplicit or ode
    std::string odeSolver;  // ode: seulex or Rosenbrock34
    scalar deltaTChemIni = 0;
    scalar deltaTChemMax = scalar(1e15);  // OpenFOAM GREAT
    scalar Treact = 0;
    // EulerImplicit
    scalar cTauChem = 1;
    bool eqRateLimiter = false;
    // ode (odeCoeffs)
    scalar absTol = scalar(1e-15), relTol = scalar(1e-4);
    int maxSteps = 10000;
    scalar safeScale = scalar(0.9), alphaInc = scalar(0.2), alphaDec = scalar(0.25), minScale = scalar(0.2),
           maxScale = 10;
    // chemistryType method TDAC (v1912 TDACChemistryModel): solved cell by
    // cell on the host; reduction when active.
    bool tdac = false;
    bool reduction = false;
    enum Reduction { DAC, DRG, DRGEP, PFA, EFA };
    Reduction reductionMethod = DAC;
    bool reductionLog = false;
    scalar reductionTol = scalar(1e-4);
    std::vector<std::string> initialSet;
    // DAC's automaticSIS: the starting species follow from the cell's state
    // (see AutoSis); the fuel is given by mass fractions.
    bool automaticSIS = false;
    std::vector<std::pair<std::string, double>> fuelSpecies;
    double phiTol = 1e-4, NOxThreshold = 1800;
    bool forceFuelInclusion = false;
    // tabulation ISAT (clean-room, Pope 1997 / Contino et al. 2011)
    bool tabulation = false;
    double isatTolerance = 1e-4;
    double scaleOther = 1, scaleT = 2500, scaleP = 1e15, scaleDeltaT = 1;
    std::vector<std::pair<std::string, double>> scaleSpecies;
    long maxNLeafs = 5000, chPMaxLifeTime = 100, checkEntireTreeInterval = 1, minBalanceThreshold = 30;
    int maxGrowth = 10, maxNumNewDim = 0;
    double maxDepthFactor = 2;
    bool growPoints = true;
    bool variableTimeStep = false;  // adjustTimeStep or localEuler
    // OpenFOAM 13's chemistryModel (a Foundation case with OpenFOAM 13's
    // forms): mass-fraction EulerImplicit from the old-time state, with the
    // fast or exact jacobian (chemistryProperties `jacobian`).
    bool of13 = false;
    scalar minKc = scalar(1e-6);  // the least equilibrium constant of a reversible reaction (v2412: VSMALL)
    bool exactJacobian = false;
};

// Reads constant/chemistryProperties and combustionProperties; refuses
// what is not implemented. on = false when the chemistry is off or the
// combustion model is none or inactive. With a phase name the files are
// combustionProperties.<phase> and chemistryProperties.<phase> (the
// reactingEulerFoam phase models).
// TDAC is refused unless allowTdac (the solvers that skip inactive species).
ChemistrySettings readChemistrySettings(const io::Case& c, bool combustion = true, const std::string& phase = "",
                                        bool allowTdac = false);
// constant/chemistryProperties alone (chemFoam: no combustion model), into s.
ChemistrySettings readChemistryProperties(const io::Case& c, ChemistrySettings s, const std::string& phase = "");

// Parses the reactions of a foamChemistryFile (its "reactions" dictionary)
// against the species and their thermo; refuses unsupported reaction types.
Mechanism readReactions(const io::Dictionary& chemistryFile, const std::vector<std::string>& species,
                        const std::vector<ThermoProperties>& thermo, bool of13 = false);

namespace isat {
class Table;
}

// One term of a gathered sum (the warp-per-cell chemistry): + or - s times
// entry idx of a buffer.
struct ChemGatherItem {
    int idx = 0;
    int neg = 0;
    scalar s = 0;
};

struct TableQueries;
struct TableAnswer;
struct TableStore;

class Chemistry {
public:
    Chemistry(const fv::FvContext& ctx, const FluidThermo& thermo, const ChemistrySettings& settings);
    ~Chemistry();
    Chemistry(const Chemistry&) = delete;
    Chemistry& operator=(const Chemistry&) = delete;

    // Integrates the chemistry over deltaT in every cell (OpenFOAM
    // StandardChemistryModel::solve): rho = psi p, T, p and Y from the
    // thermo. Fills the reaction rates.
    void solve(scalar deltaT);
    // The same with a time span per cell (EDC: the residence time of the
    // fine structures).
    void solve(const scalar* deltaTCells);
    // OpenFOAM 13's chemistryModel::solve (settings of13): from the
    // old-time T, p and Y (the current Y and T, which the caller has not
    // changed since the time step began), with rho0 the solver's old-time
    // density and p0 the old-time pressure: RR_i = rho0 (Y_i - Y0_i)/deltaT.
    void solveFoundation(scalar deltaT, const scalar* deltaTCells, const scalar* rho0, const scalar* p0);
    // phaseSurfaceArrhenius reactions: the phases whose surface area per
    // unit volume they need, and that area per cell (device), set before
    // each solve (OpenFOAM 13 preEvaluate: phase.diameter().Av()).
    const std::vector<std::string>& surfacePhases() const { return surfacePhases_; }
    void setSurfaceArea(std::size_t slot, const scalar* Av);
    // The return value of v1912's StandardChemistryModel::solve after the
    // last solve: the smallest chemical time step over the reacting cells
    // (before the deltaTChemMax clamp), GREAT if none reacted.
    scalar deltaTMin() const;
    // deltaTChem of one cell (initially initialChemicalTimeStep).
    scalar deltaTChem(label cell) const;
    // The smallest deltaTChem of this process's cells.
    scalar minDeltaTChem() const;
    // Chemical time scale per cell (StandardChemistryModel::tc): nReaction
    // sum(c) / sum over reactions and products of stoich pf cf; SMALL
    // without chemistry. With settings of13, OpenFOAM 13's chemistryModel::tc:
    // sum(c) sum_r (wf + wr) / sum_r (wf^2 + wr^2), wf = sum over products
    // of stoich omegaf, wr = sum over reactants of stoich omegar (vGreat
    // when nothing reacts).
    void tc(scalar* out) const;
    bool on() const { return settings_.on; }
    // Reaction rate of specie i [kg/m^3/s], one value per cell.
    const scalar* RR(label i) const { return RR_.data() + static_cast<std::size_t>(i) * nCells_; }
    // Net molar rate [kmol/m^3/s] of reaction ri in every cell at the
    // current state (StandardChemistryModel::omegaI; c = rho Y/W, no Treact
    // test), as v1912's calculateRR uses it.
    void reactionRate(label ri, scalar* out) const;
    label nSpecie() const { return nSpecie_; }
    // Qdot = -sum_i Hc_i RR_i [W/m^3], per cell.
    void Qdot(scalar* out) const;
    label nReactions() const { return static_cast<label>(reactions_.size()); }
    // The reactions on the host and the molecular weights of the species.
    const std::vector<ReactionData>& hostReactions() const { return hostReactions_; }
    scalar W(label i) const { return W_[static_cast<std::size_t>(i)]; }
    // diffusionMulticomponent::correct: the species rates from one fuel
    // rate Rijk per reaction (each species of reaction k gets
    // -+Rijk stoich W/fuelStoic/WFuel, reactions in order, from zero).
    void setReactionRatesFromFuel(const std::vector<const scalar*>& Rijk, const std::vector<label>& fuel);

    // Public because it holds device lambdas (nvcc rejects extended
    // lambdas in private member functions).
    void solveImpl(scalar deltaT, const scalar* deltaTCells);
    void startHostChemistry(const void* cellChem, const std::vector<label>& cells, const scalar* deltaTCells,
                            label nScalar, label nInt);
    void finishHostChemistry(const std::vector<label>& cells);
    void scatterHostChemistry(label K, int hostFailed);

    // Whether TDAC's reduction has made specie i active so far (always true
    // without reduction). v1912 also counts the species read from a field
    // file as active, and writes and solves only active species.
    bool reducedActive(label i) const { return active_.empty() || active_[static_cast<std::size_t>(i)]; }
    // v1912 TDAC with reduction: a specie read from its own field file
    // starts active (the others start inactive and unwritten).
    void setActive(label i) {
        if (!active_.empty()) active_[static_cast<std::size_t>(i)] = 1;
    }
    // OpenFOAM's syncSpeciesActive across the processes (collective).
    void syncActive();
    // TDAC's TabulationResults field (written at every write time): 0 at
    // the start, then per cell 0 (added to the table), 1 (grown) or 2
    // (retrieved, and every cell without tabulation).
    bool tdac() const { return settings_.tdac; }
    const std::vector<scalar>& tabulationResults() const { return tabulationResults_; }

private:
    const FluidThermo& thermo_;
    ChemistrySettings settings_;
    label nCells_ = 0;
    int nSpecie_ = 0;
    Array<ReactionData> reactions_;
    std::vector<std::string> surfacePhases_;
    std::vector<const scalar*> surfaceAreaHost_;
    Array<const scalar*> surfaceArea_;
    Array<scalar> efficiencies_;
    Array<scalar> deltaTChem_;
    Array<scalar> dtMin_;
    Array<scalar> work_;
    Array<int> iwork_;
    Array<int> failed_;
    // The stiff cells solved on the host (solveImpl): the ODE work of each
    // cell in the last solve, the cells the kernel skips, and the host
    // copies the host cells are solved from.
    Array<int> cost_;
    std::vector<int> costHost_;
    Array<unsigned char> skip_;
    Array<scalar> hostVals_;
    Array<int> hostInts_;
    struct HostChem;
    std::shared_ptr<HostChem> host_;
    std::vector<label> hostChemistryCells(label nc) const;
    Array<scalar> RR_;
    Array<scalar> Hc_;
    // Warp-per-cell integration (VELA_CHEM_WARP=1): the species rates and
    // the jacobian entries as gathers (see TeamMech in chemistry.cpp).
    Array<int> spStart_, termStart_, entryPos_, entryStart_;
    Array<ChemGatherItem> spItems_, entryItems_;
    int nTerms_ = 0;
    void buildGathers(const Mechanism& mech);
    std::vector<ReactionData> hostReactions_;
    std::vector<scalar> W_;
    // TDAC
    void makeTable();
    void solveTdac(scalar deltaTUniform, const scalar* deltaTCells);
    // Reduction without a table: all cells in one batch (on the GPU in a CUDA
    // build). rho: the density, or null for psi p.
    void solveReduced(scalar deltaTUniform, const scalar* deltaTCells, const scalar* rho, const scalar* p);
    // OpenFOAM 13 chemistryModel with tabulation (and reduction), from the
    // old-time Y, T and the given density and pressure.
    void solveTdac13(scalar deltaTUniform, const scalar* deltaTCells, const scalar* rho0, const scalar* p0);
    // Integrates a cell the table has no answer for (Y, T, p, rho, deltaT);
    // called for several cells at once.
    using TableMiss = std::function<void(const scalar*, scalar, scalar, scalar, scalar, TableAnswer&)>;
    void tabulate(const TableQueries& in, const TableMiss& solveMiss);
    std::vector<scalar> hostEfficiencies_;
    std::vector<ThermoProperties> hostSpecies_;
    Array<scalar> atoms_;  // per specie C, H, O, N atoms (DRGEP, EFA, automaticSIS)
    std::vector<scalar> hostAtoms_;
    std::vector<int> initialSet_;  // species indices, ascending
    AutoSis autoSis_;
    std::vector<char> active_;
    std::vector<scalar> tabulationResults_;
    label timeSteps_ = 0;
    std::unique_ptr<isat::Table> table_;
    std::unique_ptr<TableStore> tableStore_;
    // VELA_PROFILE: copies in, lookups, solves and growth, copies out.
    double tableSeconds_[4] = {0, 0, 0, 0};
    double tableLookups_ = 0, tableHits_ = 0;
    long tableAdded_ = 0;  // records added in the last solve
};

}  // namespace vela::thermo
