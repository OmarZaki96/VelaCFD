// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Premixed / partially-premixed turbulent combustion with the Weller
// flame-wrinkling model (OpenFOAM v1912 XiFoam): heheuPsiThermo with a
// homogeneous (b) or inhomogeneous (ft, b) mixture in absolute enthalpy,
// the regress variable b, the flame wrinkling Xi and the laminar flame
// speed Su. Per time step: continuity, then PIMPLE outer iterations of
// momentum, ft, b (with the Su and Xi models), the unburnt-gas enthalpy
// hau, the enthalpy ha (one multivariate convection scheme
// div(phi,ft_b_ha_hau)) and reactingFoam's pressure corrector.

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class XiSolver : public CompressibleSolver {
public:
    // movingMesh: XiDyMFoam (the mesh of a dynamicMeshDict moves);
    // engineMesh: XiEngineFoam (the engine mesh of constant/engineGeometry);
    // pdr: PDRFoam (its flame models come from constant/PDRProperties, so
    // combustionProperties only gives the flame speed and the ignition).
    XiSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false, bool engineMesh = false,
             bool pdr = false);
    int run() override;
    void step();
    // OpenFOAM 14 bSource/bXiQdot fields after the b solve (public: CUDA
    // device lambdas need a public enclosing function).
    void storeBSource14(const Array<scalar>* bSource);

    // constant/combustionProperties: ignite/ignitionSites (OpenFOAM's
    // ignition and ignitionSite).
    struct IgnitionSite {
        Vec3 location;
        scalar diameter = 0, start = 0, duration = 0, strength = 0;
        std::vector<label> cells;
        std::vector<scalar> volumes;
        long long timeIndex = -1;  // of the last search (moving meshes)
    };
    void findIgnitionCells(IgnitionSite& s) const;
    bool igniting() const;
    bool ignited() const;

    // Algorithm building blocks; public because nvcc does not allow device
    // lambdas in private member functions.
    void computeMultivariateWeights();
    void solveFt(bool finalIter);
    void solveB(bool finalIter);
    void solveUnburntEnergy(bool finalIter);
    // The unstrained laminar flame speed (constant or Gulders), cells and
    // boundary faces.
    fv::volScalarField laminarFlameSpeed() const;
    // fvc::ddt(rho, K) per cell (Euler / backward).
    Array<scalar> ddtRhoK();
    // StCorr.H: the flame kernel area correction while igniting (1 else).
    scalar stCorrection(const fv::volScalarField& b, const fv::surfaceScalarField& nf, scalar dMgb,
                        const fv::DivScheme& stScheme, const fv::GradScheme& gradB);
    // ignite.H: the ignition sources of the b equation.
    void addIgnition(fv::fvScalarMatrix& eqn, const fv::volScalarField& b, const fv::volScalarField& rhou);
    void addWriteData(std::vector<io::FieldData>& data) const override;
    // A mesh swap (meshToMesh) also maps Xi, Su and Tu.
    void snapshotExtraData(std::vector<io::FieldData>& data) const override;
    void saveSolverState(std::vector<double>& state) const override;
    // OpenFOAM 14 meshToMesh: every registered field is mapped as it is
    // (the gases' thermo fields and the stale phase fractions included).
    void snapshotData14(std::vector<io::FieldData>& data) const;
    void restoreSolverState(const std::vector<double>& state) override;

    // OpenFOAM 13 XiFluid (a Foundation case): combustionProperties
    // laminarFlameSpeed/flameWrinkling, the bXiIgnition fvModels and the
    // module's thermophysicalPredictor (ft, b with the ignition kernel's Xi
    // correction, then the Xi model before the Su model, hau, ha).
    struct Ignition13 {
        std::string name;
        bool always = false;  // bXiIgnited
        std::vector<label> cells;
        scalar start = 0, duration = 0, strength = 0;
        // XiCorr: planar, cylindrical or spherical kernel area.
        std::string corr;
        std::vector<label> corrCells;
        scalar thickness = 0, fraction = 1, bMin = scalar(0.001);
        // multiCycleConstantbXiIgnition: ignites every period (from start)
        // and resets the solver (burnt gas to egr, b and Xi to 1) once each
        // cycle's combustion has lasted combustionDuration.
        bool multiCycle = false;
        double period = 0, combustionDuration = 0;
        mutable bool reset = true;
        double relTime(double t) const { return std::fmod(t - double(start), period); }
    };
    void readFoundation13();
    bool igniting13() const;
    bool igniting13(const Ignition13& g) const;
    bool ignited13() const;
    // multiCycleConstantbXiIgnition's reset (OpenFOAM 13 XiFluid::reset):
    // true if a cycle's combustion ends at this time.
    bool cycleEnds13() const;
    void resetMixture13();
    void solveEgr13(bool finalIter, const fv::volScalarField& Db);
    void step13();
    void thermophysicalPredictor13(bool finalIter);
    void solveFt13(bool finalIter, const fv::volScalarField& Db);
    void solveFu13(bool finalIter, const fv::volScalarField& Db, const Array<scalar>& bSource);
    void solveB13(bool finalIter, const fv::volScalarField& Db);
    void solveUnburntEnergy13(bool finalIter, const fv::volScalarField& Db);
    // XiEq (equilibrium model) and the generation rate G (KTS) on cells
    // and boundary faces.
    fv::volScalarField xiEq13() const;
    fv::volScalarField xiG13() const;
    fv::volScalarField xiProfile13(const fv::volScalarField& b) const;
    // up = sqrt(2/3 k) and tauEta = sqrt(|muu/(rhou epsilon)|).
    // momentumTransport.epsilon() of OpenFOAM 13 (kEpsilon family, kEqn,
    // kOmegaSST).
    fv::volScalarField turbulenceEpsilon13() const;
    void turbulenceScales13(fv::volScalarField& up, fv::volScalarField& tauEta) const;
    // The Xi of the kernel correction (XiCorr): Xi times the correction
    // of each igniting model.
    fv::volScalarField xiCorr13(const fv::volScalarField& b, const fv::surfaceScalarField& nf, scalar dMgb);
    fv::volScalarField sigmas13(const fv::volVectorField& n) const;
    fv::surfaceScalarField phiXi13(const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                                   const fv::volScalarField& b, const fv::volScalarField& mgb,
                                   const fv::surfaceScalarField& nf) const;
    void correctXi13(bool finalIter, const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                     const fv::volScalarField& mgb, const fv::volVectorField& n, const fv::surfaceScalarField& nf);
    void correctSu13(bool finalIter, const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                     const fv::volScalarField& mgb, const fv::volVectorField& n, const fv::surfaceScalarField& nf);

    // OpenFOAM 14 XiFluid (a Foundation 14 case): the ubRhoThermo of an
    // unburnt and a burnt gas (CompressibleSolver's makeUbThermo14), the
    // bounded implicit b predictor with a MULES corrector (burn), then the
    // unburnt and burnt gas enthalpies h.u and h.b.
    void readFoundation14();
    void step14();
    void thermophysicalPredictor14(bool finalIter);
    void burn14(bool finalIter);
    // Public: they hold device lambdas (CUDA's extended-lambda rule).
    void correctXi14();
    fv::volScalarField xiEq14() const;
    void correctSu14();
    void solveXi14(const fv::volVectorField& n, const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                   bool finalIter);
    void addIgnition14(const fv::volScalarField& mgb, Array<scalar>& srcDiag);
    void correctAlphat14();
    const fv::volScalarField* nut14() const;
    // HuSolve (unburnt) / HbSolve: stab is bStab or cStab, bSource the b
    // equation's source.
    void solveH14(bool unburnt, bool finalIter, const Array<scalar>& stab, const Array<scalar>& bSource);
    // Species k of the gas (uInhomogeneous fu.u, uInhomogeneousEGR fu.u and
    // egr.u, bInhomogeneous ft.b): ubSolve with the combustion source
    // Sp(bSource, Y) (u) or Su(-bSource Yp) (b, Yp the prompt mass fraction).
    void solveY14(bool unburnt, label k, bool finalIter, const Array<scalar>& stab, const Array<scalar>& bSource,
                  const Array<scalar>& bcC, const Array<scalar>& bcB, const Array<scalar>& bc0,
                  const fv::volScalarField& D, const fv::volScalarField& G);
    // ubMixtureMap::prompt: the burnt gas's ft from the unburnt cells (fu,
    // or fu + egr/(stoic + 1) with EGR).
    Array<scalar> promptFt14() const;
    // The heat of formation of a gas's mixture on cells and boundary faces.
    void hf14(const thermo::FluidThermo& gas, Array<scalar>& cells, Array<scalar>& boundary) const;
    // fvmStab: stab (Euler ddt(rho, f) + upwind div(phi, f) -
    // uncorrected laplacian(interpolate(D), f)), row by row.
    fv::fvScalarMatrix stabMatrix14(const Array<scalar>& stab, const fv::volScalarField& D, fv::volScalarField& f,
                                    const TimeLevels<scalar>& f0);
    // ubRhoThermo's alphau = rho b/rho_u and alphab = rho c/rho_b, set
    // when the thermo is corrected.
    void updateAlphaUb14();
    // OpenFOAM 14 viscousHeating of the unburnt or burnt gas: fvc::div of
    // dotInterpolate(magSf devTau_gas, U) on the cells.
    fv::volScalarField viscousHeating14(bool unburnt) const;

protected:
    // Xi and Su besides the compressible fields (XiReactionRate).
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;

    int nGeometricD() const;

    label bIndex_ = 0, ftIndex_ = -1, fuIndex_ = -1, egrIndex_ = -1;
    // combustionProperties.
    std::string SuModel_, XiModel_, flameSpeedModel_;
    scalar sigmaExt_ = 0, XiCoef_ = 0, XiShapeCoef_ = 0, uPrimeCoef_ = 1;
    scalar SuConst_ = 0, equivalenceRatio_ = 0;
    // Gulders coefficients of the fuel.
    scalar gW_ = 0, gEta_ = 0, gXi_ = 0, gF_ = 0, gAlpha_ = 0, gBeta_ = 0;
    // RaviPetersen correlation: pressure and equivalence-ratio points,
    // flattened alpha/beta polynomials (offset and length per interval and
    // pressure point).
    Array<scalar> rpP_, rpEqR_, rpA_, rpB_;
    Array<label> rpAOff_, rpALen_, rpBOff_, rpBLen_;
    scalar rpTRef_ = 1;
    void readRaviPetersen(const io::Dictionary& d, const char* eqKey = "EqRPoints");
    bool ignite_ = false;
    std::vector<IgnitionSite> sites_;
    io::Dictionary combustionDict_;
    // Fields: Xi, Su (read) and St = Xi Su.
    io::FieldData XiData_, SuData_;
    std::unique_ptr<fv::volScalarField> Xi_, Su_, St_;
    scalar SuMin_ = 0, SuMax_ = 0;
    // Multivariate convection weights of div(phi,ft_b_ha_hau).
    Array<scalar> mvWeights_;
    bool engine_ = false;  // XiEngineFoam
    bool mvXi_ = false;    // PDRFoam: Xi is in the multivariate table
    // OpenFOAM 13 XiFluid.
    bool foundation13_ = false;
    std::string su13_, xi13_, xiEq13_, profile13_, xiG13_;
    scalar xiConst13_ = 1, suConst13_ = 0, xiEqConst13_ = 0, xiEqCoeff13_ = scalar(0.62), xiEqSuMin13_ = 0;
    scalar shape13_ = 1, geta13_ = scalar(0.28), gin13_ = -1, sigmaExt13_ = 0;
    bool writeXi13_ = false, writeSu13_ = false;
    std::vector<Ignition13> ign13_;
    // OpenFOAM 14 XiFluid.
    bool foundation14_ = false, ignited14_ = false, restartChecked14_ = false;
    // The burnt gas fields have old levels (from the first ignition on;
    // a mesh swap clears them).
    bool burntOld14_ = false;
    // c's old level after a mesh swap: made from c at its first use (cOldLazy14_), for that step only (cOldSet14_).
    bool cOldLazy14_ = false, cOldSet14_ = false;
    Array<scalar> cOld14_;
    scalar bMin14_ = scalar(1e-3), mgbCoeff14_ = scalar(1e-3);
    // OpenFOAM 14 Xi model: 0 uniformConstant, 1 equilibrium, 2 transport;
    // XiEq 0 constant, 1 Gulder; profile uniform (0), linear (1), cubic (2).
    int xiModel14_ = 0, xiProfile14_ = 0, xiEqModel14_ = 0;
    scalar XiEq14_ = 1, xiShape14_ = 1, XiEqCoeff14_ = scalar(0.62), SuMin14_ = 0, Geta14_ = scalar(0.28);
    bool strainReduction14_ = true;
    bool predictTransport14_ = true;
    io::FieldData Xi14Data_;
    TimeLevels<scalar> Xi0_14_;
    // Unstrained laminar flame speed: constant (0), Gulder (1) or RaviPetersen (2).
    int suModel14_ = 0;
    scalar gW14_ = 0, gEta14_ = 0, gXi14_ = 0, gF14_ = 0, gAlpha14_ = 0, gBeta14_ = 0, Phi14_ = 1;
    // constantbXiIgnition (timed) and bXiKernelCorr.
    struct Ign14 {
        std::string name;
        bool always = false;
        std::vector<label> cells;
        double start = 0, duration = 0;
        // Repeated ignition (bXiTimedIgnition): the time since the last
        // start is fmod(t - start, period); past combustionDuration the
        // solver resets to unburnt gas once per cycle.
        double period = 1e300, combustionDuration = 1e300;
        bool resetDone = true;
        scalar strength = 0;
    };
    struct KernelCorr14 {
        std::vector<label> cells;
        std::size_t ignition = 0;
        double duration = 0;
        scalar bMin = 0, thickness = 0, fraction = 1, area = 0;
        int shape = 0;  // 0 cylindrical, 1 spherical, 2 planar
    };
    std::vector<Ign14> ign14_;
    std::vector<KernelCorr14> kernel14_;
    bool igniting14(const Ign14& g, double duration) const;
    bool ignited14() const;
    bool ignited14At(double t) const;
    // bXiTimedIgnition::ignited()'s reset check at the step's first
    // fvModels lookup, and XiFluid::reset() (multi-cycle runs with EGR).
    void checkReset14();

public:  // (nvcc: device lambdas need a public enclosing function)
    void reset14();

protected:
    // RAS: each gas's unityLewisEddyDiffusivity alphat = rho_gas nut/Prt.
    io::FieldData alphatU14Data_, alphatB14Data_;
    std::unique_ptr<fv::volScalarField> alphatU14_, alphatB14_;
    scalar PrtU14_ = 1, PrtB14_ = 1;
    // compressible::alphatWallFunction patches of alphat.u/.b: their Prt (0 elsewhere).
    std::vector<scalar> wallPrtU14_, wallPrtB14_;
    std::unique_ptr<fv::surfaceScalarField> alphaPhiu14_, alphaPhib14_;
    Array<scalar> alphau14_, alphab14_;    // cells
    Array<scalar> alphau14B_, alphab14B_;  // boundary faces
    bool viscousHeatingU14_ = false, viscousHeatingB14_ = false;
    TimeLevels<scalar> b0_14_, hu0_14_, hb0_14_;
    // The b-equation source (OpenFOAM 14's registered bSource) and the heat
    // release rate bSource (hf_b - hf_u) that the bXiQdot function object
    // writes, both of the last corrector.
    std::unique_ptr<fv::volScalarField> bSource14_, bXiQdot14_;
    TimeLevels<scalar> Yu0_14_, Yb0_14_;  // fu.u, ft.b (inhomogeneous gases)
    TimeLevels<scalar> Yegr0_14_;         // egr.u (uInhomogeneousEGR)
};

// XiDyMFoam: XiFoam on a moving mesh.
class XiDyMSolver : public XiSolver {
public:
    XiDyMSolver(const std::string& caseDir, std::ostream& log) : XiSolver(caseDir, log, true) {}
};

// XiEngineFoam: XiFoam in an internal combustion engine: the engine mesh
// moves at the start of each step (crank-angle time with crankConRod), the
// momentum equation is not relaxed and has no fvOptions, the pressure
// equation is coldEngineFoam's, and logSummary.<start>.dat gets the mean p,
// T, u' and 1 - mean b every step.
class XiEngineSolver : public XiSolver {
public:
    XiEngineSolver(const std::string& caseDir, std::ostream& log) : XiSolver(caseDir, log, false, true) {}
};

}  // namespace vela::solvers
