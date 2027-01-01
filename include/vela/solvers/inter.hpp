// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two incompressible, isothermal, immiscible fluids with a volume-of-fluid
// interface (OpenFOAM interFoam), on a static mesh:
//
//  * phase fraction alpha.<phase1> transported with the volumetric flux
//    plus an interface compression flux cAlpha |phi/|Sf|| nHatf alpha
//    (1 - alpha), kept bounded by MULES (explicit, or the semi-implicit
//    MULESCorr form: implicit upwind predictor + limited correction), with
//    optional sub-cycles;
//  * mixture rho = alpha1 rho1 + alpha2 rho2, viscosity from the phases'
//    dynamic viscosities, plus the eddy viscosity of an incompressible
//    turbulence model run on the mixture viscosity;
//  * surface tension sigma K grad(alpha) with K = -div(nHatf) (continuum
//    surface force), gravity through p_rgh = p - rho g.h, both included in
//    the face fluxes so that a still interface stays still;
//  * PISO/PIMPLE pressure-velocity coupling on p_rgh.
//
// Every field stays on the device; see docs/multiphase.md for the mapping to
// OpenFOAM and the settings that are refused.

#include <memory>
#include <optional>
#include <set>
#include <string>
#include <typeinfo>
#include <vector>

#include "vela/fv/acmi_scaling.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/mplic.hpp"
#include "vela/fv/mules.hpp"
#include "vela/fv/overset.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::functionObjects {
class CellPointInterpolation;
}

namespace vela::solvers {

class InterSolver : public IncompressibleSolver {
public:
    InterSolver(const std::string& caseDir, std::ostream& log);
    ~InterSolver() override;

    int run() override;
    // One time step (all outer and pressure correctors), after the time
    // increment.
    virtual void step();
    bool crankNicolsonOnMovingMesh() const override;

    // Access for tests.
    const fv::volScalarField& alpha1() const { return *alpha1_; }
    const fv::volScalarField& rho() const { return *rho_; }
    // The mixture's laminar dynamic viscosity (where the solver forms one).
    const fv::volScalarField* mixtureMu() const { return mu_.get(); }
    // Static pressure p = p_rgh + rho g.h (p() is p_rgh).
    const fv::volScalarField& pStatic() const { return *pStatic_; }
    const fv::surfaceScalarField& rhoPhi() const { return *rhoPhi_; }
    // Interface curvature.
    const fv::volScalarField& K() const { return *K_; }
    scalar phaseVolume() const;  // sum(alpha1 V)

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // alphaEqnSubCycle.H: the phase-fraction equation (with sub-cycles),
    // then rho and the mixture properties.
    void solveAlpha(bool finalIter);
    // One alphaEqn.H with time step dt; returns the mass flux of the step.
    void alphaEqn(scalar dt, bool finalIter);
    // Viscosity (nu, rho*nu) and interface normal / curvature from alpha1.
    virtual void correctMixture();
    void correctInterface();
    virtual void updateRho();
    // ESI and v1912 interFoam-family solvers create rho READ_IF_PRESENT and
    // store its old time at once, so a restart's first step takes the old
    // density from a written rho file. False where OpenFOAM's solver never
    // reads it (twoLiquidMixingFoam, OpenFOAM 13/14 modules).
    virtual bool readsWrittenRho() const;
    // Replace rho's cell values with the start time's rho file (if any).
    void readWrittenRho();
    // The MULES corrector's under-relaxation alpha1 = 0.5 alpha1 + 0.5
    // alpha10 of the internal values; overset v2412 interpolates each
    // operation's result at the acceptors.
    virtual void blendAlphaCorrection(scalar* alpha1, const scalar* alpha10);
    // alpha2 = 1 - alpha1 after an alpha solve.
    virtual void correctAlpha2();
    // The density whose snGrad enters the buoyancy face force (rho; v2412
    // overInterDyMFoam: cellMask*rho). Null: rho.
    virtual std::unique_ptr<fv::volScalarField> faceForceDensity() const { return nullptr; }
    // Surface tension minus gravity face force (per unit area):
    // interpolate(sigma K) snGrad(alpha1) - ghf snGrad(rho).
    fv::surfaceScalarField pRghFaceForce() const override;
    std::unique_ptr<fv::fvVectorMatrix> assembleUEqn(bool finalIter);
    // CorrectPhi at start-up: makes phi divergence free with pcorr (then
    // logs the continuity errors of phi unless logContinuity is false).
    void correctPhiInitial(bool logContinuity = true);
    virtual void alphaCourantNumber(scalar& mean, scalar& max) const;
    // co, alphaCo: the Courant numbers just computed for this time step
    // (alphaCo unused when initial).
    void setDeltaT(bool initial, scalar co, scalar alphaCo);
    // Extra upper bound on maxDeltaFact (icoReactingMultiphaseInterFoam's
    // alpha-ddt and diffusion limits); none by default.
    virtual double extraMaxDeltaTFactor() const { return 1e300; }
    // Further lines logged after the interface Courant number.
    virtual void logAlphaCourantExtras() {}
    // Called on every step of a refining mesh before the mesh update.
    virtual void beforeMeshRefinement() {}
    // Local time stepping (ddtSchemes default localEuler): the per-cell
    // reciprocal time step from the local flow and interface Courant
    // numbers, smoothed and damped (OpenFOAM VoF setRDeltaT.H).
    void setRDeltaT();
    bool localTimeStepping() const { return lts_; }
    const Array<scalar>& rDeltaT() const { return rDeltaT_; }
    // maxMinusOne: "Max(alpha) - 1 = " (v2412 compressibleInterIsoFoam).
    void logPhaseFraction(bool maxMinusOne = false);
    // Fields of the start-up (createFields.H, createAlphaFluxes.H).
    void initFields();
    // Crank-Nicolson ddt(rho,U): ddt0(rho,U) read on a restart.
    void readRhoUDdt0();

    // Phase-fraction sources (compressibleInterFoam's alphaSuSp.H): fills
    // Sp, Su and divU (per cell) for the current alpha1 and the transport
    // flux phiCN; false (the default) when there are none.
    virtual bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                              Array<scalar>& divU);
    // rhoPhi from the alpha flux: alphaPhi10 (rho1 - rho2) + phiRho rho2.
    virtual void rhoPhiFromAlphaFlux(const fv::surfaceScalarField& phiRho);
    // Called at the start of each alpha equation (each sub-cycle), before
    // the first alphaSources call.
    virtual void alphaEqnStart(const fv::surfaceScalarField& /*phiCN*/) {}
    // v2412 overset solvers: a field result's acceptor pass (interpolation
    // at the interpolated cells); none elsewhere.
    bool acceptorPasses() const { return v24_ && overset_ && !overset_->solving(); }
    void acceptorPass(scalar* x) const {
        if (acceptorPasses()) overset_->interpolateResult(x);
    }
    // Overset members (inter_overset.cpp). setupOverset: the stencil
    // interpolation and the masks (all 1 until the first update).
    void setupOverset();
    // After the motion (first outer corrector): the stencil, U's boundary
    // conditions, the fields (interpolateOversetFields), gh, the masks,
    // Uf and phi = Sf & Uf blended with the old face mask, the mixture,
    // phi *= faceMask, phi relative.
    void updateOverset();
    virtual void interpolateOversetFields() {}
    // Whether U's patch i is an overset mesh patch (its condition may be
    // another type with patchType overset).
    bool oversetMeshPatch(label i) const;
    Array<scalar> faceMask(const Array<scalar>& cellMask) const;
    // CourantNo.H / alphaCourantNo.H: surfaceSum(|localMin(cellMask) phi|),
    // a field whose evaluation interpolates the acceptor cells.
    // v2412 courant: phiMask = localMin(cellMask + interpolatedCells).
    Array<scalar> maskedFluxSum(bool v24Courant = false) const;
    void oversetCourantNumber(scalar& mean, scalar& max) const;
    void oversetAlphaCourantNumber(scalar& mean, scalar& max) const;
    // v2412: an overset patch's values follow its interpolated cells.
    void oversetPatchFromCells(fv::volScalarField& f) const;
    // v2412 divDevRhoReff(rho, U) on an overset mesh: - div((rho*nuEff)*
    // dev2(T(grad(U)))) - laplacian(rho*nuEff, U), each field result
    // interpolated at the acceptors (nuEff = nut + nu its own result).
    void oversetStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU);
    // Further explicit momentum terms, before the stress (driftFluxFoam's
    // fvc::div(tauDm)).
    virtual void addMomentumTerms(fv::fvVectorMatrix& /*UEqn*/) {}
    // Terms added to the assembled momentum equation (after the fvOptions,
    // before the relaxation): interIsoFoam's v2412 porosity.
    virtual void finishMomentumEquation(fv::fvVectorMatrix& /*UEqn*/) {}
    // The stress divergence of the momentum equation from a model per phase
    // (compressibleInterFoam twoPhaseTransport): added to UEqn in place of
    // the mixture's divDevRhoReff when this returns true.
    // (OpenFOAM 13 incompressibleVoF twoPhaseTransport: rho_i times each
    // phase's stress.)
    virtual bool addPhaseStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU);
    // OpenFOAM 13 incompressibleVoF simulationType twoPhaseTransport: a
    // laminar model per phase (constant/momentumTransport.<phase>: Stokes or
    // Maxwell) on the phase fraction and the phase's alpha flux. Public only
    // because the functions hold extended __device__ lambdas.
    struct PhaseTransport13;
    std::vector<std::shared_ptr<PhaseTransport13>> phaseTransport13_;
    void readPhaseTransport13();
    // Old levels (phase fractions, sigma) at the start of a time step.
    void phaseTransport13StepStart();
    // alphaPhi1 and alphaPhi2 = phi - alphaPhi1, as the alpha predictor
    // leaves them.
    void phaseTransport13Fluxes();
    // momentumTransport.correct(): the Maxwell phases' sigma equations.
    void correctPhaseTransport13(bool finalIter);
    void phaseTransport13WriteData(std::vector<io::FieldData>& data) const;

    // OpenFOAM 13 VoFCavitation fvModels (incompressibleVoF's VoFCavitation
    // and compressibleVoF's compressible::VoFCavitation): the cavitation
    // model's constants, by value for device kernels. Public only because
    // the functions below hold extended __device__ lambdas.
    struct VoFCavitation {
        int model = -1;        // 0 Kunz, 1 Merkle, 2 SchnerrSauer; -1: none
        bool liquid2 = false;  // the liquid is phase 2
        // Kunz: UInf holds sqr(UInf); Merkle: UInf holds 0.5 sqr(UInf) tInf
        // and mcMerkle Cc/UInf; SchnerrSauer: n holds (4 pi n)/3 and
        // alphaNuc 1 + alphaNuc.
        scalar pSat = 0, Cc = 0, Cv = 0, UInf = 0, tInf = 0, n = 0, alphaNuc = 0, mcMerkle = 0;
    };
    // Reads the (single) VoFCavitation fvModel of `models` (entry name,
    // file) into `cav`; leaves it unset when there is none.
    void readVoFCavitation(const std::vector<std::pair<std::string, std::string>>& models, VoFCavitation& cav);
    // incompressibleVoF's VoFCavitation: the model, read at start-up.
    VoFCavitation vofCavitation_;
    // incompressibleVoF: mDot12Alpha (pressure false) or mDot12P per cell,
    // from the current p and alphas and the constant phase densities.
    void vofCavitationRates(bool pressure, Array<scalar>& m1, Array<scalar>& m2) const;
    // incompressibleVoF alphaSuSp: Su and Sp of the alpha1 equation.
    void vofCavitationAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp) const;
    // sourceProxy(alpha1, p_rgh) + sourceProxy(alpha2, p_rgh): per cell
    // diagonal and source coefficients.
    void vofCavitationPressureSource(Array<scalar>& diag, Array<scalar>& source) const;
    // fvc::ddt(rho) + fvc::div(rhoPhi), the momentum equation's Sp.
    void vofCavitationContinuity();
    // OpenFOAM 13 waveForcing: fvc::ddt(rho) + fvc::div(rhoPhi) per cell,
    // with its own Crank-Nicolson ddt0(rho) (created at the first call,
    // advanced once per step). Public: it holds device lambdas.
    Array<scalar> waveContinuity();
    void addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) override;
    void appendOldTimeData(std::vector<io::FieldData>& data) const override;
    Array<scalar> vofCavPDiag_, vofCavPSrc_, vofCavContErr_;

protected:
    // rhoPhi for the function objects (surfaceFieldValue of rhoPhi).
    void registerFunctionObjectFields() override {
        if (rhoPhi_) ctx_->registry().add(*rhoPhi_);
    }
    // overInterDyMFoam (OverInterSolver): the same set-up on a
    // dynamicOversetFvMesh.
    InterSolver(const std::string& caseDir, std::ostream& log, bool overset);
    // For a derived solver that reads its own phase properties and fields:
    // only the common set-up (support checks) runs here.
    // How an application applies MRF zones: not at all, or interFoam's
    // terms (Coriolis force, relative flux, zero-filtered ddtCorr, pressure
    // constraint) with or without MRF.correctBoundaryVelocity(U) in UEqn
    // (compressibleInterFoam has none).
    enum class MRFUse { none, full, noBoundaryVelocity };
    struct DeferSetup {
        // The derived solver's momentum transport is in compressible form
        // (rho-weighted models), as compressibleInterFoam's and
        // driftFluxFoam's; false for twoLiquidMixingFoam's incompressible
        // models.
        bool compressible = true;
        // An incompressible mixture: the pressure needs a reference level
        // when no boundary fixes it.
        bool pressureReference = false;
        // The solved pressure (cavitatingFoam: p).
        std::string pressureName = "p_rgh";
        // dynamicMeshDict motion / refinement allowed (the derived solver
        // then sets up the motion, e.g. setupCorrectPhiAndMotion or
        // compressibleInterDyMFoam's own, and handles the mesh update).
        bool movingMesh = false;
        bool refiningMesh = false;
        // MRF zones as the derived application applies them (none: the
        // application never reads MRFProperties, so MRF zones are refused).
        MRFUse mrf = MRFUse::none;
        // dynamicOversetFvMesh (overCompressibleInterDyMFoam).
        bool overset = false;
        // No reference level even when no boundary fixes the pressure
        // (OpenFOAM 13's incompressibleMultiphaseVoF).
        bool noPressureReference = false;
        // It adds and removes cell layers (dynamicMotionSolverTopoFvMesh).
        bool layerChanges = false;
        // OpenFOAM 13 non-conformal couples are stitched again at each move.
        bool stitchMovingCouples = false;
        // A region of a multi-region case (its files under the region's
        // directories; the multi-region solver drives the time loop).
        std::string region = {};
    };
    // initCorrectPhi.H and createUfIfPresent.H: the start-up flux
    // correction and, on a dynamic mesh, the motion set-up and rAU.
    // initialCorrectPhi false: no initCorrectPhi.H, and rAU is created
    // whether or not correctPhi is on (interPhaseChangeDyMFoam).
    void setupCorrectPhiAndMotion(bool initialCorrectPhi = true);
    // cyclicACMI `scale` (OpenFOAM v2412): rescaled at every time step.
    void setupAcmiScaling();
    std::unique_ptr<fv::AcmiScaling> acmiScaling_;
    InterSolver(const std::string& caseDir, std::ostream& log, DeferSetup);
    // fvSolution alpha controls (alphaControls.H) and interfaceProperties'
    // sigma (a value or the constant surfaceTensionModel) from `d`.
    void readFoundationAlphaControls(const io::Dictionary& alphaControls);
    virtual void readAlphaControls();
    // allowLiquid: OpenFOAM Foundation's `sigma { type liquidProperties;
    // phase <phase>; }` (the liquid thermo's sigma(p, T), sigmaValues()).
    void readSigma(const io::Dictionary& d, const std::string& file, bool allowLiquid = false);
    // The surface tension per cell and boundary face when sigma comes from
    // a liquid thermo (sigmaLiquidPhase_ set).
    virtual void sigmaValues(Array<scalar>& cells, Array<scalar>& boundary) const;

    // Name of the written alpha flux field (alphaPhi0.<phase1>, or OpenFOAM 13/14's alphaPhi.<phase1>).
    std::string alphaPhiName() const;
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    // v1912 registers the mass flux rhoPhi (surfaceFieldValue on it);
    // OpenFOAM 13 also registers the phase-fraction flux as alphaPhi.<phase>.
    const fv::surfaceScalarField* findExtraSurfaceField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void snapshotExtraData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* laminarViscosityField() const override { return nu_.get(); }
    // v1912 interFoam creates alphaPhiUn (zero) for scalarTransport and
    // never sets it; its derived applications do not create it. OpenFOAM
    // v2412 sets it to the last unlimited alpha flux (alphaPhiUnV2412_).
    bool zeroFluxField(const std::string& name) const override {
        return name == "alphaPhiUn" && typeid(*this) == typeid(InterSolver);
    }
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    const fv::volScalarField* ddtCorrDensity() const override { return rho_.get(); }
    const fv::volScalarField* forceDensityField() const override { return rho_.get(); }
    // v2412 incompressibleInterPhaseTransportModel with `density variable`
    // (turbulenceProperties): the momentum transport model is the phase
    // form with alpha = rho, the mixture density, convected by rhoPhi
    // (phaseIncompressibleTurbulenceModel); `uniform` (the default, and
    // v1912) the incompressible one on phi.
    const fv::volScalarField* densityField() const override { return rhoVariable_ ? rho_.get() : nullptr; }
    const fv::surfaceScalarField& turbulenceFlux() const override { return rhoVariable_ ? *rhoPhi_ : *phi_; }
    const fv::surfaceScalarField* turbulenceVolumetricFlux() const override {
        return rhoVariable_ ? phi_.get() : nullptr;
    }
    // Public: nvcc refuses extended __device__ lambdas inside non-public
    // member functions.
public:
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;

protected:
    // Reads `density` for the applications that build
    // incompressibleInterPhaseTransportModel (v2412 interFoam, interIsoFoam
    // and overInterDyMFoam); called before the model is created.
    void readTurbulenceDensity();
    bool rhoVariable_ = false;
    // Plain interFoam only: the derived solvers' pressure, viscosity and
    // turbulence differ.
    const fv::volScalarField* mixtureForceDensityField() const override {
        return typeid(*this) == typeid(InterSolver) ? rho_.get() : nullptr;
    }
    // With ghost values (coupled faces read the neighbour's value).
    const scalar* localRDeltaT() const override { return lts_ ? rDeltaTField_->internal().data() : nullptr; }

    void readProperties();
    void checkSupport();
    MRFUse mrfUse_ = MRFUse::full;

    // -fvm::Sp(momentumSp, U) in the momentum equation (compressible:
    // the continuity error), or null.
    const Array<scalar>* momentumSp_ = nullptr;
    // Over alpha sub-cycles, the time-weighted mean of the alpha flux
    // (compressibleInterFoam's alphaPhi1), kept when trackAlphaPhiMean_.
    bool trackAlphaPhiMean_ = false;
    Array<scalar> alphaPhiMean_;
    // OpenFOAM 13/14 alphaPhi.<phase2> = phi - alphaPhi1 at the alpha solve
    // (made when a function object asks for it).
    mutable std::unique_ptr<fv::surfaceScalarField> alphaPhi20_;

public:
    // (Public: nvcc refuses extended __device__ lambdas inside non-public
    // member functions.)
    void updateAlphaPhi2(const scalar* alphaPhi1) const;

protected:
    // How the alpha sources enter the MULES limiter and the explicit
    // update: compressibleInterFoam's (Su = -Sp alpha1 in a correction,
    // Su + divU min(alpha1, 1) explicitly) or interPhaseChangeFoam's
    // (divU (alpha10 - alpha100) - Sp alpha10, and divU alpha1 + Su).
    enum class AlphaSourceForm { compressible, phaseChange };
    AlphaSourceForm alphaSourceForm_ = AlphaSourceForm::compressible;
    // interFoam zeroes the compression flux coefficient on boundary faces;
    // interPhaseChangeFoam keeps it.
    bool zeroBoundaryPhic_ = true;
    // driftFluxFoam: the relative flux phir = flux(Udm) replaces the
    // interface compression (alphaPhiUn = flux(phi, alpha1) + flux(phir,
    // alpha1)), and MULES bounds alpha1 by [0, alphaMax].
    const fv::surfaceScalarField* driftPhir_ = nullptr;
    scalar alphaMax_ = 1;
    // twoLiquidMixingFoam: no relative flux at all (alphaPhiUn = flux(phi,
    // alpha1)), so neither the compression nor "div(phirb,alpha)".
    bool noRelativeFlux_ = false;
    // MPPICInterFoam: alpha1 is transported with the carrier flux
    // alphaPhic (in the compression flux and the transport), and MULES and
    // the implicit predictor see the carrier volume fraction alphac (and its
    // old-time value) as the density. Null: phi and one.
    const fv::surfaceScalarField* alphaFlux_ = nullptr;
    const Array<scalar>* mulesRho_ = nullptr;
    const Array<scalar>* mulesRho0_ = nullptr;
    // interFoam sets the first time step from maxCo (setInitialDeltaT.H).
    bool initialDeltaT_ = true;
    // interFoam limits the time step by the interface Courant number too
    // (maxAlphaCo); interPhaseChangeFoam by maxCo alone.
    bool alphaCourantControl_ = true;
    // Gradient scheme name of the interface normal: interfaceProperties'
    // "nHat"; interMixingFoam's three-phase properties take the plain
    // grad(alpha.<phase1>).
    std::string nHatGradName_ = "nHat";

    // constant/transportProperties as read by readProperties().
    const io::Dictionary* transportDict_ = nullptr;
    // Phases.
    std::string phase1_, phase2_;
    scalar rho1_ = 0, rho2_ = 0, nu1_ = 0, nu2_ = 0, sigma_ = 0;
    std::string sigmaLiquidPhase_;

    // Alpha controls (fvSolution/solvers/alpha.<phase1>).
    label nAlphaCorr_ = 1, nAlphaSubCycles_ = 1;
    // OpenFOAM v2412 writes <alpha>_0 (the step's starting alpha) once a step
    // has sub-cycled alpha (the sub-cycle keeps the old-old level).
    bool writeAlpha0_ = false;
    // OpenFOAM Foundation: sub-cycles as a function of the interface Courant
    // number of the step's start (ceil of the value, at least 1).
    std::unique_ptr<fv::Function1<scalar>> nAlphaSubCyclesFn_;
    long long nAlphaSubCyclesIndex_ = -1;
    // The interface Courant number of the step's start (before the mesh
    // moves), at time index stepAlphaCoIndex_.
    double stepAlphaCo_ = 0;
    long long stepAlphaCoIndex_ = -1;
    void updateAlphaSubCycles();
    bool MULESCorr_ = false, alphaApplyPrevCorr_ = false;
    // MULESCorr predictor solves whose tolerance was tightened for the
    // multicolour sweep order (see alphaPredictorSolver).
    std::set<std::string> alphaTolChecked_;
    // The linear solver of the MULESCorr predictor `name` (nCells cells).
    linalg::LinearSolver& alphaPredictorSolver(const std::string& name, label nCells);
    scalar cAlpha_ = 0, icAlpha_ = 0, scAlpha_ = 0;
    fv::mules::Controls mulesControls_;
    // OpenFOAM Foundation (13) VoF: div(phi,alpha) is "Gauss
    // interfaceCompression <scheme> <cAlpha>" (or noInterfaceCompression
    // <scheme>, or a plain scheme): the alpha flux is phi times the face
    // value <scheme> + cAlpha sign(phi) a (1 - a) nHatf/|Sf| (a the linear
    // face value; no compression on non-coupled boundary faces), bounded to
    // [0, 1]. foundationAlphaScheme_ is <scheme>.
    // OpenFOAM 13's alpha controls, MULES limiter and interfaceCompression
    // scheme (set by the Foundation compressibleVoF mode before
    // readAlphaControls; Foundation incompressibleVoF cases still go through
    // the v1912 translation).
    bool foundationVoF_ = false;
    bool lazyRho0AtFirstUEqn_ = false;  // rebuilt on the run's first step, before the old rho was made
    bool lazyRho0_ = false;  // incompressibleVoF: rho's old level made on the first step's momentum equation
    bool foundationCompression_ = false;
    // The face value is bounded to [0, 1] only with interfaceCompression
    // (a plain scheme is OpenFOAM's plain flux).
    bool foundationClamp_ = false;
    // OpenFOAM 13 incompressibleDriftFlux: the high-order alpha flux is
    // flux(phi + phir, alpha) (phir = flux(Udm)), the predictor's phi alone.
    const fv::surfaceScalarField* foundationPhir_ = nullptr;
    fv::DivScheme foundationAlphaScheme_;
    // OpenFOAM 13 div(phi,alpha) Gauss MPLIC (1) or PLIC <scheme> (2): the
    // base face values (upwind, or <scheme> as above) corrected in the cut
    // cells (vela/fv/mplic.hpp), point values as volPointInterpolation.
    int foundationPlic_ = 0;
    const PolyMesh* plicMesh_ = nullptr;
    std::vector<Vec3> plicMeshPoints_;  // moving meshes: the points plicCutter_ was built for
    std::unique_ptr<functionObjects::CellPointInterpolation> plicPoints_;
    std::unique_ptr<fv::Mplic> plicCutter_;
    void plicCorrect(const fv::volScalarField& alpha, const fv::surfaceScalarField& phi,
                     fv::surfaceScalarField& faceAlpha);
    scalar deltaN_ = 0;

    io::FieldData alpha1data_;
    std::unique_ptr<fv::volScalarField> alpha1_, alpha2_, rho_, nu_, rhoNu_, mu_, K_, rDeltaTField_;
    // Local time stepping: the processor patches the smoothing waves cross.
    std::vector<parallel::ProcessorPatch> ltsProcs_;
    // ... and the geometry in PolyMesh face numbering (fvc::sweep's face centres).
    std::unique_ptr<MeshGeometry> ltsGeometry_;
    std::unique_ptr<fv::surfaceScalarField> rhoPhi_, alphaPhi10_, nHatf_, alphaPhiCorr0_;
    // OpenFOAM v2412 interFoam (plain InterSolver, v2412 banner): the
    // unlimited alpha flux of the last alpha corrector, which scalarTransport's
    // phase form convects with (v1912: a zero field). Null otherwise.
    std::unique_ptr<fv::surfaceScalarField> alphaPhiUnV2412_;
    Array<scalar> rho0_;  // rho at the start of the time step
    // Crank-Nicolson ddt(rho,U): rho at the start of the previous step and
    // the stored derivative ddt0(rho,U) with this step's coefficients.
    Array<scalar> rho00_;
    Array<Vec3> ddt0RhoU_;
    scalar rhoUCoef_ = 1, rhoUOffCentre_ = 0;
    // Crank-Nicolson ddt0(rho,U): creation step (-2: read on a restart), the
    // step without an advance (creation, or the restart's start).
    long long rhoUCnIndex_ = -1, rhoUCnSteps_ = 0, rhoUCnStart_ = -1;
    Array<scalar> ddt0Rho_;
    long long rhoCnIndex_ = -1, rhoCnStart_ = -1;
    // OpenFOAM 13 phase-fraction sources (waveForcing): correct() at the
    // start of each PIMPLE iteration.
    void correctVoFSources();
    // The momentum transport's copy of the mixture viscosity, refreshed.
    void refreshLaminarNu();
    // Crank-Nicolson momentum with Crank-Nicolson alpha: the end-of-step
    // alpha flux of the previous step (OpenFOAM's alphaPhi10.oldTime()).
    Array<scalar> alphaPhi10Old_;
    bool hasAlphaPhi10Old_ = false;
    // alpha1 at the start of the time step (or sub-cycle) for ddt(alpha).
    Array<scalar> alphaOld_, alphaStepOld_;
    // Crank-Nicolson ddt(alpha): off-centring coefficient (0 = Euler) and
    // the old boundary values of alpha1.
    scalar alphaOcCoeff_ = 0;
    // A moving mesh's flux has no old level until phiCN first asks for it
    // (the mesh-face velocity replaces it in ddtCorr): it is then a copy of
    // the current flux, kept for the rest of that time step.
    bool phiOldRequested_ = false;
    Array<scalar> alphaOldB_;
    bool hasAlphaPhiCorr0_ = false;
    // Local time stepping: 1/deltaT per cell (and times nAlphaSubCycles for
    // the alpha sub-cycles).
    bool lts_ = false;
    Array<scalar> rDeltaT_, rSubDeltaT_;
    // Time seen by the interface correction inside alpha sub-cycles.
    std::optional<double> interfaceTime_;
    long long startTimeIndex_ = 0;
    // The per-cell 1/deltaT of the alpha equation, or null without LTS.
    const scalar* alphaRDeltaT() const;
    bool restartAlphaPhi_ = false;

    // Overset (overInterDyMFoam): the interpolation, cellMask (0 in hole
    // cells, current and previous step's), interpolatedCells (0 in
    // interpolated cells).
    std::shared_ptr<fv::Overset> overset_;
    Array<scalar> cellMask_, cellMaskOld_, interpolatedCells_;
    // v2412 interIsoFoam porosity per cell (empty: none). Weights the
    // phase fraction and the Courant numbers by the pore volume.
    Array<scalar> poreFraction_;
    bool masksSet_ = false;
    // OpenFOAM v2412 overset rules (io::v2412Dialect()).
    bool v24_ = false;
};

// overInterDyMFoam: interFoam on overset meshes (dynamicOversetFvMesh).
class OverInterSolver : public InterSolver {
public:
    OverInterSolver(const std::string& caseDir, std::ostream& log);
    void step() override;
    // Building blocks (public for nvcc's device lambdas).
    void interpolateOversetFields() override;
    void ghAcceptorPasses(scalar* ghCells) override;
    void correctPRghOverset(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o, bool ddtCorr);
    void phaseChangeStaticPressure();
    bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                      Array<scalar>& divU) override;
    void courantNumber(scalar& mean, scalar& max) const override { oversetCourantNumber(mean, max); }
    void alphaCourantNumber(scalar& mean, scalar& max) const override { oversetAlphaCourantNumber(mean, max); }
    // OpenFOAM v2412 (io::v2412Dialect()): every field result is
    // interpolated at the acceptors, one pass per operation.
    void correctMixture() override;
    void updateRho() override;
    void blendAlphaCorrection(scalar* alpha1, const scalar* alpha10) override;
    void correctAlpha2() override;
    std::unique_ptr<fv::volScalarField> faceForceDensity() const override;
    bool addPhaseStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU) override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    // overInterPhaseChangeDyMFoam's pressure corrector (HbyA built directly,
    // adjustPhi, the mass transfer terms, the reference level on p).
    bool phaseChange_ = false;
    bool adjustFringe_ = false;

private:
    label adjustZone_ = -1;
    Array<scalar> divRhoPhi_;
    bool firstOversetUpdate_ = true;
    std::unique_ptr<fv::volScalarField> lastRAU_;  // rAU of the last corrector at a write time
};

}  // namespace vela::solvers
