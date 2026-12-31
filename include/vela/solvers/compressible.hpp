// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <initializer_list>

// Pressure-based compressible solvers reading OpenFOAM cases:
//   RhoSimpleSolver  steady SIMPLE / SIMPLEC     (rhoSimpleFoam equivalent)
//   RhoPimpleSolver  transient PISO / PIMPLE     (rhoPimpleFoam equivalent)
//   SonicSolver      transient PIMPLE, transonic (sonicFoam equivalent)
// with the energy equation in sensible enthalpy or internal energy, the
// thermophysical models of vela/thermo/fluid_thermo.hpp, the transonic
// formulation and OpenFOAM's pressure limits (pressureControl). phi is the
// mass flux. They share the case set-up, time control, logging and
// function objects of the incompressible solvers.

#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <string>

#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/radiation.hpp"
#include "vela/solvers/single_step.hpp"
#include "vela/solvers/thermal_baffle.hpp"
#include "vela/thermo/chemistry.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

// Per-field interpolation schemes of a multivariate convection term:
// "Gauss multivariateSelection { field scheme; ... }" or one scheme for all
// of `names` (src/solvers/xi.cpp).
std::vector<fv::InterpScheme> multivariateSchemes(const io::Dictionary& fvSchemes, const std::string& term,
                                                  const std::vector<std::string>& names);

// Old-time levels of a field as OpenFOAM keeps them: the old level is
// created by its first use (a copy of the field then), shifted at each new
// time step, and the old-old level is created by its first use (a copy of
// the old level), then shifted too.
template <class T>
struct TimeLevels {
    Array<T> c0, b0, c00, b00;  // cells and boundary faces
    bool has0 = false, has00 = false;
    // Restart (OpenFOAM's <field>_0 file): the old level, and the old-old
    // level as a copy of it, as OpenFOAM creates them on reading.
    void seed(const Array<T>& c, const Array<T>& b) {
        c0 = c.clone();
        b0 = b.clone();
        c00 = c.clone();
        b00 = b.clone();
        has0 = has00 = true;
    }
    // First use of the old level: copy the current values.
    void ensure0(const Array<T>& c, const Array<T>& b) {
        if (has0) return;
        c0 = c.clone();
        b0 = b.clone();
        has0 = true;
    }
    void ensure00() {
        if (has00) return;
        c00 = c0.clone();
        b00 = b0.clone();
        has00 = true;
    }
    // New time step (the field as it is now becomes the old level).
    void advance(const Array<T>& c, const Array<T>& b) {
        if (!has0) return;
        if (has00) {
            c00 = std::move(c0);
            b00 = std::move(b0);
        }
        c0 = c.clone();
        b0 = b.clone();
    }
};

// Coefficients of the Euler / backward time derivative of the current step:
// ddt(x) = rDt*(c*x - c0*x0 + c00*x00). Euler: c = c0 = 1, c00 = 0.
struct DdtCoeffs {
    scalar rDt = 0, c = 1, c0 = 1, c00 = 0;
    bool backward = false;
    // Local time stepping (localEuler): the reciprocal time step per cell
    // and per face (linear interpolate of the cell values); null otherwise.
    const scalar* rDtCells = nullptr;
    const scalar* rDtFaces = nullptr;
    VELA_HD scalar cell(label c) const { return rDtCells ? rDtCells[c] : rDt; }
    VELA_HD scalar face(label f) const { return rDtFaces ? rDtFaces[f] : rDt; }
};

class CompressibleSolver : public IncompressibleSolver {
public:
    // rhoPimpleFoam: U's levels live in U0_ (fvm::ddt(rho,U) makes the old-old one).
    bool velocityHasOldOld() const override { return U0_.has00; }
    // buoyant: the p_rgh solvers (vela/solvers/buoyant.hpp), which solve for
    // p_rgh and keep the thermodynamic pressure p in pStatic_.
    // rhoIO false: the density is neither read nor written (reactingFoam).
    // movingMesh: the solver moves the mesh of a dynamicMeshDict
    // (rhoPimpleFoam).
    // premixed: XiFoam (heheuPsiThermo, which the others refuse).
    // buoyantLts: a buoyant solver with local time stepping (reactingParcelFoam,
    // rhoReactingBuoyantFoam).
    // validateTurbulence false: the application never calls
    // turbulence->validate() (rhoPimpleAdiabaticFoam), so nut keeps its read
    // values until the first turbulence->correct().
    CompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                       bool buoyant = false, const std::string& region = "", bool rhoIO = true, bool movingMesh = false,
                       bool premixed = false, bool overset = false, bool engineMesh = false,
                       bool crankNicolsonMotion = false, bool buoyantLts = false, bool validateTurbulence = true);
    ~CompressibleSolver() override;

    thermo::FluidThermo& thermo() { return *thermo_; }
    const thermo::FluidThermo& thermo() const { return *thermo_; }
    const fv::volScalarField& rho() const { return *rho_; }
    const fv::volScalarField& T() const { return thermo_->T(); }
    // Turbulent thermal diffusivity; null when laminar.
    const fv::volScalarField* alphat() const { return alphat_.get(); }
    // Called before the energy equation is assembled (multi-region
    // coupled temperature conditions).
    void setBeforeEnergy(std::function<void()> f) { beforeEnergy_ = std::move(f); }
    // OpenFOAM v2412's implicitly coupled regions (chtMultiRegionFoam with
    // useImplicit walls): solveEnergy hands the assembled energy equation to
    // the sink instead of solving it; finishEnergy then does what follows
    // the solution (fvOptions correct, thermo correct, radiation).
    void setEnergySink(std::function<void(fv::fvScalarMatrix&&)> f) { energySink_ = std::move(f); }
    void finishEnergy(bool finalIter);
    // Extra fields written with the region's fields (multi-region: the
    // water film thickness of humidityTemperatureCoupledMixed walls).
    void setExtraWriteData(std::function<void(std::vector<io::FieldData>&)> f) { extraWrite_ = std::move(f); }
    // The thermodynamic pressure p (the solved pressure, except for the
    // buoyant solvers, which solve for p_rgh).
    const fv::volScalarField& thermoPressure() const { return *pt_; }

    // Algorithm building blocks. Public because nvcc does not allow device
    // lambdas inside private or protected member functions.

    DdtCoeffs ddtCoeffs(const std::string& term = "ddt(rho,U)") const;
    // OpenFOAM 13 backwardDdtScheme: Euler (deltaT0 great) while the field
    // vf has fewer than two old levels, and every evaluation makes the
    // old-old level of the fields it reads (`touched`, a copy of the old
    // one). So on the run's first step only a field's first backward ddt
    // is Euler; later ones (the pressure equation's fvc::ddt(rho) after the
    // rho equation, the outer correctors) are backward with deltaT0 =
    // deltaT. Fields are keyed by address. Other dialects: ddtCoeffs(term).
    // fieldSeen: the field's old-old level was already made elsewhere (an
    // advective condition's backward form reads it: VolField::backwardDdtSeen).
    DdtCoeffs ddtCoeffs(const std::string& term, const void* vf, std::initializer_list<const void*> touched,
                        bool fieldSeen = false) const;
    mutable std::vector<const void*> bwSeen13_;
    mutable long long bwSeenStep13_ = -1;
    // OpenFOAM 13/14 restart: the fields with no <field>_0 file (he and K
    // never have one), which make their old level lazily in the first
    // step, as on time step 1.
    std::vector<const void*> restartLazy13_;
    // OpenFOAM 13/14: the fields a restart read with their <field>_0 (two old
    // levels on its first step, whatever the time index).
    std::vector<const void*> restartRead13_;
    // rho = thermo.rho() (cells and boundary faces).
    void rhoFromThermo();
    // K = 0.5 |U|^2 (cells and boundary faces).
    void updateK();
    // ddt(rho, U) + div(phi, U) + divDevRhoReff(U), relaxed.
    std::unique_ptr<fv::fvVectorMatrix> assembleMomentumRho(bool finalIter);
    // Energy equation (EEqn.H of rhoSimpleFoam / rhoPimpleFoam), followed
    // by thermo.correct().
    void solveEnergy(bool finalIter);
    // A boolean entry of the PIMPLE/SIMPLE dictionary (false when absent).
    bool algorithmSwitch(const std::string& key) const;
    // Momentum resistance added after the momentum equation's relaxation
    // (rhoPorousSimpleFoam's porosity zones).
    void addMomentumResistance(fv::fvVectorMatrix& /*UEqn*/) override {}
    // Further explicit sources of the energy equation (right-hand side),
    // added after the diffusion term: the buoyant solvers' rho (U.g).
    virtual void addEnergySource(fv::fvScalarMatrix& /*E*/) {}
    // Further right-hand side terms of the momentum equation, before
    // fvOptions (reactingParcelFoam: parcels.SU(U)).
    virtual void addMomentumSource(fv::fvVectorMatrix& /*UEqn*/) {}
    // OpenFOAM 13/14 clouds fvModel of a multicomponentFluid with p_rgh (a
    // region of a foamMultiRun case, or a single-region fire): the cloud
    // <name> of constant/[<region>/]<name>Properties. setUp once; evolve is
    // clouds::correct (once per time step, before the predictors); write
    // into the time (and region) directory.
    void setUpFoundationCloud(const std::string& name = "cloud");
    // The cloud of a single-region case's constant/fvModels, if it has the
    // clouds model.
    void setUpFoundationCloudModel();
    lagrangian::KinematicCloud* foundationCloud();
    void evolveFoundationCloud();
    void writeFoundationCloud(const std::string& timeDir) const;
    // A coupled cloud's sources (the clouds fvModel's addSup, explicit
    // schemes): SU(U) in the momentum, Sh(he) in the energy, SYi in the
    // species; V Srho (null without a coupled cloud) in rhoEqn and the p_rgh
    // equation.
    const scalar* foundationCloudRhoSource() const;
    bool foundationCloudCoupled() const;
    void addFoundationCloudMomentum(fv::fvVectorMatrix& UEqn);
    void addFoundationCloudSpecie(fv::fvScalarMatrix& eqn, label specie);
    // rho (U.g) and Sh(he).
    void addFoundationCloudEnergy(fv::fvScalarMatrix& E);
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override;
    // Right-hand side of rhoEqn (solveContinuity), per cell: an explicit
    // mass source (kg/s, source += S) or a per-volume source (kg/m3/s)
    // taken implicitly as SuSp(S/rho, rho), each null when absent.
    const scalar* continuitySource_ = nullptr;
    struct FoundationCloud;
    std::shared_ptr<FoundationCloud> foundationCloud_;
    const scalar* continuitySuSp_ = nullptr;
    // reactingParcelFoam's rhoEqn: fvOptions(rho) (scalarSemiImplicitSource).
    bool continuityRhoOptions_ = false;
    // OpenFOAM 13 form of continuitySuSp_: Sp(neg(S) S/rho, rho) + pos0(S) S.
    bool continuitySemi13_ = false;
    // OpenFOAM 13 fvModels with continuity sources that follow the flux
    // (volumeBlockage): their mass rates are taken again for each rhoEqn
    // and pressure equation (flowMass_, kg/s per cell).
    bool flowMassSources_ = false;
    Array<scalar> flowMass_;
    const scalar* flowMassSource();
    // Pressure corrector (pEqn.H / pcEqn.H).
    void correctPressureRho(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // The p_rgh pressure corrector of the buoyant solvers (buoyantSimpleFoam,
    // buoyantPimpleFoam; o.parcelPRgh: reactingParcelFoam): the p_rgh
    // equation, the flux and velocity corrections, p from p_rgh, its level,
    // and rho. Needs gh (makeGh). Defined in buoyant.cpp.
    void correctPressurePRgh(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // p_rgh = p - rho gh on cells and boundary faces.
    void pRghFromP();
    // p += shift on cells and boundary faces.
    void shiftThermoPressure(scalar shift);
    // The hydrostaticPressure function object (buoyant solvers). Defined
    // in buoyant.cpp.
    std::string hydrostaticPressure(const functionObjects::HydrostaticPressureRequest& r) override;
    // p = p_rgh' + rho gh + pRef on the cells and the assignable patches.
    void thermoPressureFrom(const fv::volScalarField& pRgh, scalar pRef);
    // rho (U.g) on the right-hand side of the energy equation.
    void addBuoyancyEnergySource(fv::fvScalarMatrix& E);
    // Continuity (rhoEqn.H): solves ddt(rho) + div(phi) = 0 for rho.
    void solveContinuity();
    // OpenFOAM 13/14 PIMPLE simpleRho (SIMPLErho) in a transient run: no
    // continuity equation before the loop, and rho from the thermo (relaxed)
    // after each pressure corrector.
    bool foundationSimpleRho() const;
    // compressibleContinuityErrs.H: rho against thermo.rho().
    void compressibleContinuityErrors();
    // thermo.correctRho(psi*p - psip0, rhoMin, rhoMax) with the
    // thermodynamic pressure.
    // thermo.correctRho(psi*p - psip0) (clipped to rhoMin/rhoMax), or with
    // twoPart thermo.rho() -= psip0 then += psi*p (unclipped).
    void correctThermoRho(const fv::volScalarField& psip0, bool clip = true, bool twoPart = false);
    // dpdt = fvc::ddt(p) of the thermodynamic pressure (if thermo.dpdt()).
    void updateDpdt();
    // Transient part of the pressure equation of the solved pressure p_:
    // fvc::ddt(rho) per cell and psi*correction(fvm::ddt(p_)) as diagonal
    // and source coefficients.
    void pressureDdtTerms(Array<scalar>& ddtRho, Array<scalar>& corrDiag, Array<scalar>& corrSource);
    // reactingFoam's transient part fvm::ddt(psi, p) in the same form
    // (ddtRho zero).
    void legacyPressureDdt(Array<scalar>& ddtRho, Array<scalar>& corrDiag, Array<scalar>& corrSource);
    // fvc::ddtCorr(rho, U, phi) weighted by rhorAUf, added to phiHbyA (with
    // MRF zones, zeroed on their faces first).
    // faceMask: the correction times it (overset: the old face mask);
    // phiOld: the old flux phi.oldTime() even on a moving mesh
    // (fvc::ddtCorr(rho, U, phi) without rhoUf, overBuoyantPimpleDyMFoam).
    void addRhoDdtCorr(const fv::surfaceScalarField& rhorAUf, fv::surfaceScalarField& phiHbyA,
                       const scalar* faceMask = nullptr, bool phiOld = false);
    // constrainPressure: fixedFluxPressure gradients of p from the mass flux
    // phiHbyA, rho and U on the boundary and the face coefficient gammaB
    // (per boundary face).
    void constrainPressureRho(fv::volScalarField& p, const fv::surfaceScalarField& phiHbyA, const scalar* gammaB);
    // - div((rho*nuEff)*dev2(T(grad(U)))) - laplacian(rho*nuEff, U) with
    // nuEff = mu/rho (laminar).
    fv::fvVectorMatrix divDevRhoReff();
    // OpenFOAM adjustPhi on the mass flux; returns p.needReference().
    bool adjustMassFlux(fv::surfaceScalarField& phiHbyA);
    // OpenFOAM pressureControl::limit; returns true if limits are set.
    // clipped (optional): whether a limit changed p.
    bool limitPressure(bool* clipped = nullptr);
    // Explicit relaxation of a field towards its previous iterate, cells
    // and boundary faces (OpenFOAM GeometricField::relax).
    static void relaxField(fv::volScalarField& f, const Array<scalar>& prevC, const Array<scalar>& prevB, scalar alpha);
    // Start of a time step / SIMPLE iteration: old-time levels and the
    // previous iterates of the relaxed fields.
    void storeOldTimesRho();
    void storePrevIterRho();
    void courantNumberRho(scalar& mean, scalar& max) const;
    // Momentum transport (compressible::momentumTransportModel): nu =
    // mu/rho, the model update, then alphat = rho*nut/Prt with its wall
    // functions (OpenFOAM EddyDiffusivity::correctNut).
    void correctTurbulence(bool finalIter);
    void updateAlphat();
    bool alphatEvaluated_ = false;  // updateAlphat ran (a frozen model keeps that alphat)
    // A compressible::alphatJayatillekeWallFunction patch and its coefficients.
    struct JayatillekePatch {
        label patchi;
        scalar Prt, kappa, E;
    };
    // compressible::alphatJayatillekeWallFunction on its patches: alphat_w
    // from the thermal law of the wall, with the heat flux lagged on the
    // previous wall alphat (alphaEffB = CpByCpv (alpha + alphat_old) on the faces).
    void alphatJayatillekeWallFunction(const JayatillekePatch& jp, const Array<scalar>& alphaEffB);
    // An alphatFilmWallFunction patch (surface films) and its coefficients.
    struct AlphatFilmPatch {
        label patchi;
        scalar B, yPlusCrit, Cmu, kappa, Prt;
    };
    // alphatFilmWallFunction: alphat_w = max(0, rho_w u_tau f/y_n - alpha_w)
    // with f from the thermal log law blown by the film's mass transfer
    // (zero without it).
    void alphatFilmWallFunction(const AlphatFilmPatch& fp);
    // The mass leaving a surface film per boundary face in its last step
    // (nutkFilmWallFunction, alphatFilmWallFunction); boundary-face numbering.
    void setWallMassTransfer(const Array<scalar>& m);
    // Local time stepping (ddtSchemes default localEuler, rhoPimpleFoam's
    // setRDeltaT.H): rDeltaT per cell from the local Courant number
    // (maxCo, maxDeltaT; transonic: also the psi flux), smoothed and damped.
    void setRDeltaT();
    // Copies rDeltaT_ into the registered rDeltaT field (boundary = owner
    // value) and its face interpolate.
    void publishRDeltaT();
    // Local time stepping of the species solvers: reactingFoam's
    // setRDeltaT.H (flow, Qdot with alphaTemp < 1, species with alphaY < 1;
    // also rhoReactingBuoyantFoam), or with parcel set reactingParcelFoam's
    // (flow and |hsTrans/(V deltaT) + Qdot|; hsTrans may be null).
    void setRDeltaTReacting(bool parcel, const scalar* hsTrans, const SingleStepCombustion* fire = nullptr);
    // Crank-Nicolson restart state: written ddt0 fields, read back on a restart.
    void appendCrankNicolsonMaps(std::vector<io::FieldData>& data) const;
    void readCrankNicolsonMaps();
    // fvm::ddt(rho, psi) of a model equation (Euler, backward or localEuler).
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;
    void addRhoDdt(fv::FvMatrix<SymmTensor>& eqn, const fv::VolField<SymmTensor>& psi) override;
    template <class Type>
    void addRhoDdtT(fv::FvMatrix<Type>& eqn, const fv::VolField<Type>& psi);
    const fv::volScalarField* densityField() const override { return rho_.get(); }
    const fv::volScalarField* dynamicViscosityField() const override { return &thermo_->mu(); }
    // OpenFOAM 13 (Foundation cases): the models' laminar nu = mu/rho of the
    // thermo (psi p), not of the continuity equation; v1912: null (mu/rho).
    const fv::volScalarField* laminarViscosityField() const override;
    void writeFieldsRho();
    // The radiation model (null without one).
    const Radiation* radiationModel() const { return radiation_.get(); }
    // Further fields written at output times (reactingFoam: Qdot;
    // rhoPimpleAdiabaticFoam: phiByRho).
    virtual void addWriteData(std::vector<io::FieldData>& /*data*/) const {}

    // ---- species and combustion (reactingFoam family, fireFoam, the
    // fluid regions of chtMultiRegionFoam; src/solvers/species.cpp) ----
    // Set up the species transport of a multi-component mixture: Qdot
    // (read if present) and, unless fire (fireFoam sets up its own
    // combustion model), the chemistry and its combustion model.
    void setupSpecies(bool rhoThermo, bool fire);
    // Qdot alone (read if present, else zero): the heat release field that
    // every chtMultiRegionFoam fluid region has and writes.
    void setupQdot();
    // The fvOptions/fvModels way to radiation (reactingFoam and the other
    // reacting applications without a radiation model of their own).
    void setupRadiationOption();
    void refreshDerivedEpsilon();
    bool hasSpecies() const { return inert_ >= 0; }
    // Species equations (YEqn.H); also computes the multivariate convection
    // weights, which the energy equation then uses when heMultivariate
    // (reactingFoam; chtMultiRegionFoam's energy uses div(phi,he)).
    // finalIter: the relaxation factor of the final iteration.
    void solveSpecies(bool heMultivariate = true, bool finalIter = false);
    // Y = 1 - sum of the other species, clipped at zero, on cells and
    // assignable boundary faces of the inert specie.
    void updateInert(const Array<scalar>& sumYc, const Array<scalar>& sumYb);
    // Effective dynamic viscosity mu + rho*nut (laminar: mu), cells and faces.
    fv::volScalarField muEff() const;
    // The species diffusivity: alphaEff, or OpenFOAM 13
    // nonUnityLewisEddyDiffusivity's kappa/Cp + (Prt/Sct) alphat (Sct_ > 0).
    fv::volScalarField speciesDiffusivity() const;
    // sum_i interpolate(hs_i) snGrad(Y_i), every face.
    Array<scalar> hsGradY() const;
    // OpenFOAM 13 keeps Cp as a thermo field set when the thermo is
    // corrected: from now on, store it at every energy correct (kappaEff of
    // coupled walls and nonUnityLewisEddyDiffusivity use it).
    void keepThermoCp() {
        keepThermoCp_ = true;
        thermo_->Cp(thermoCpCells_, thermoCpBoundary_);
    }
    bool keepsThermoCp() const { return keepThermoCp_ || Sct_ > 0 || temperatureHeatFlux_; }
    const Array<scalar>& thermoCpBoundary() const { return thermoCpBoundary_; }
    // OpenFOAM 13 nonUnityLewisEddyDiffusivity::divq(he), added to E:
    // -fvc::laplacian(kappaEff, T) - fvm::laplacianCorrection(alphaEff, he)
    // - fvc::div(interpolate(kappa/Cp + (Prt/Sct) alphat) hGradY magSf),
    // hGradY = sum_i interpolate(hs_i) snGrad(Y_i).
    // lapKappaEffT: fvc::laplacian(kappaEff, T) (nonUnityLewisLaplacianT).
    void addNonUnityLewisHeatFlux(fv::fvScalarMatrix& E, const Array<scalar>& lapKappaEffT);
    Array<scalar> nonUnityLewisLaplacianT() const;
    // Its boundary values (the registry's boundaryMuEff).
    Array<scalar> muEffBoundary() const;
    // eqn == rate (per cell): source += V*rate (times kappa when given).
    void addRate(fv::fvScalarMatrix& eqn, const scalar* rate, const scalar* kappa = nullptr) const;
    // reaction->correct() and Qdot = reaction->Qdot() (laminar, PaSR, EDC).
    void correctReaction();
    // diffusionMulticomponent::correct (the chemistry's species rates).
    void correctDiffusionMulticomponent();
    // OpenFOAM 13's laminar/PaSR correct (chemistry settings of13).
    void correctReaction13();
    long long chemistryTimeIndex_ = -1;
    // EDC, OpenFOAM 13/14: T and Y at the start of the time step.
    Array<scalar> edcT0_;
    std::vector<Array<scalar>> edcY0_;
    std::vector<label> dmcFuel_, dmcOx_;  // diffusionMulticomponent: per reaction
    // combustion->correct() and Qdot before the species equations (the
    // chemistry, when on; EDC also computes kappa with the chemistry off).
    virtual void correctCombustion() {
        if (singleStep_)
            correctSingleStep();
        else if (chemistry_ || (kappa_ && chem_.combustionModel == "EDC"))
            correctReaction();
    }
    // infinitelyFastChemistry, EDM and diffusion with a mixture of one
    // reaction (set up when combustionProperties names one; no chemistry).
    std::unique_ptr<SingleStepCombustion> singleStep_;
    bool setupSingleStep();
    void correctSingleStep();
    // == R(Yi) of the combustion model other than the chemistry's.
    virtual void addSpecieReactionRate(fv::fvScalarMatrix& /*eqn*/, label /*specie*/) {}
    // OpenFOAM 13/14: Qdot with the new fuel mass fraction, for the
    // radiation solved while the energy equation is built (EhrrCoeff).
    virtual void updateSemiImplicitQdot() {
        if (singleStep_ && singleStep_->semiImplicit) singleStep_->Qdot(Qdot_->internal().data());
    }
    // EEqn == Qdot (when the chemistry is on).
    void addQdot(fv::fvScalarMatrix& E) {
        // OpenFOAM 13/14 evaluate Qdot here, with the new fuel mass fraction.
        if (singleStep_ && io::foundationDialect()) {
            if (singleStep_->semiImplicit) singleStep_->Qdot(Qdot_->internal().data());
            // Its matrix R(YFuel) updates the fuel's conditions, so the next
            // fuel equation keeps the inflow faces of the flux as it is now.
            thermo_->Y(singleStep_->reaction.fuel).updateCoeffs();
        }
        if (chemistry_ || singleStep_) addRate(E, Qdot_->internal().data());
    }
    // Qdot and the combustion model's kappa.
    void addSpeciesWriteData(std::vector<io::FieldData>& data) const;

    // ---- moving mesh (rhoPimpleFoam with a dynamicMeshDict) ----
    // createRhoUfIfPresent.H: rhoUf from the file, else interpolate(rho*U).
    void setupMeshMotionRho();
    // divrhoU = div(absolute(phi)) on the mesh before the move (the source
    // of the compressible CorrectPhi).
    bool foundationRestartNotMovingYet() const;
    // thermo.psi()'s name in the field and scheme names of its version.
    std::string psiName() const;
    void storeDivRhoU();
    // OpenFOAM 13's mesh-motion pressure work (isothermalFluid::pressureWork
    // on a moving mesh): div(interpolate(rho)*meshPhi(rho, U), p/rho).
    fv::volScalarField meshPressureWork13();
    // Compressible CorrectPhi: correctUphiBCs with rho, then
    // ddt(psi, pcorr) + div(phi) - laplacian(1, pcorr) = divrhoU.
    void correctPhiAfterMotion() override;
    // phi -= interpolate(rho)*meshPhi (fvc::makeRelative(phi, rho, U)).
    void makeFluxRelative(fv::surfaceScalarField& phi, scalar sign = 1) override;
    // fvc::correctRhoUf: rhoUf = interpolate(rho*U) with its normal part
    // from the absolute mass flux. `rhoUPass` (overset v2412) is applied to
    // the cell values of rho*U before the face interpolation.
    void correctRhoUf(const std::function<void(Vec3*)>& rhoUPass = {});

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    const thermo::FluidThermo* fluidThermo() const override { return thermo_.get(); }
    const thermo::Chemistry* chemistryModel() const override { return chemistry_.get(); }
    // OpenFOAM 13's adjustTimeStepToChemistry limit (1e300 if not listed).
    double chemistryMaxDeltaT() const;
    std::unique_ptr<fv::volScalarField> speciesDiffusivityField() const override {
        if (!thermo_ || thermo_->nSpecies() == 0) return nullptr;
        return std::make_unique<fv::volScalarField>(speciesDiffusivity());
    }

public:
    // (Public: nvcc refuses extended __device__ lambdas inside non-public
    // member functions.)
    std::unique_ptr<fv::surfaceScalarField> heatFluxField() const override;

protected:
    void reloadExtraFields(const std::string& t) override;
    bool keepsOldTime(const std::string& name) const override;
    // Adaptive refinement: the fields the rebuilt solver takes over.
    void oldTimeLevelNames(std::vector<std::string>& names) const override;
    void restoreOldTimeLevels(const std::vector<std::string>& names) override;

public:  // nvcc does not allow device lambdas in non-public members
    // rhoUf as fvc::correctRhoUf leaves it: interpolate(rho*U) with its
    // normal part from the face mass flux (for writing).
    Array<Vec3> mrfRhoUf(const scalar* rc, const scalar* rb, const Vec3* uc, const Vec3* ub, const scalar* flux) const;
    void readExtraRestartOldTimes() override;
    // The density is read with its rho_0 only where OpenFOAM reads rho
    // (chtMultiRegionFoam and buoyantPimpleFoam create it NO_READ and write it).
    bool readsRestartOldTime(const std::string& name) const override {
        return rhoFromFile_ || !rho_ || name != rho_->name();
    }

protected:
    void appendOldTimeData(std::vector<io::FieldData>& data) const override;
    void snapshotExtraData(std::vector<io::FieldData>& data) const override;
    const io::Dictionary& algorithmDict() const;
    // residualControl check of steady runs on the last iteration's residuals.
    bool simpleConverged() const;
    // adjustTimeStep (setInitialDeltaT.H / setDeltaT.H); co: the Courant
    // number just computed.
    void adjustDeltaT(bool initial, scalar co);
    // Old-time levels of the thermodynamic pressure.
    TimeLevels<scalar>& ptLevels() { return buoyant_ ? pt0_ : p0_; }

    bool transient_ = false;
    bool buoyant_ = false;
    // Crank-Nicolson time derivatives allowed on a moving mesh (rhoPimpleFoam),
    // or at all (buoyantPimpleFoam): the solvers validated with them pass it
    // to the constructor.
    bool cnMotion_ = false;
    bool crankNicolsonOnMovingMesh() const override { return cnMotion_; }
    bool rhoIO_ = true;
    // thermoFoam: the energy equation in its transient form (ddt terms only
    // when transient), always with the iteration's own solver and
    // relaxation names, and without diffusion when there is no turbulence
    // model.
    bool frozenFlow_ = false;
    bool energyDiffusion_ = true;
    fv::volScalarField* pt_ = nullptr;  // thermodynamic pressure
    io::FieldData ptData_;              // buoyant: p as read
    TimeLevels<scalar> pt0_;            // buoyant: old levels of p
    // Local time stepping: reciprocal time step on cells and faces, and the
    // registered field that fvm::ddt's localEuler reads.
    bool lts_ = false;
    Array<scalar> rDeltaT_, rDeltaTf_;
    std::unique_ptr<fv::volScalarField> rDeltaTField_;
    // Decomposed local time stepping: the processor patches for fvc::smooth.
    std::vector<parallel::ProcessorPatch> ltsProcs_;
    bool rhoUfOldOldAsked_ = false;  // rhoUf.oldTime().oldTime() asked for (Crank-Nicolson)
    bool rhoUfOldWrite_ = false;     // rhoUf_0 written (its old-old kept at a store)
    long long startTimeIndex_ = 0;
    std::unique_ptr<thermo::FluidThermo> thermo_;
    // OpenFOAM 14 XiFluid (ubRhoThermo): the unburnt and burnt gas thermos
    // and the regress variable b; thermo_ holds their mixture.
    std::unique_ptr<thermo::FluidThermo> uThermo14_, bThermo14_;
    std::unique_ptr<fv::volScalarField> b14_;
    io::FieldData b14Data_;
    void makeUbThermo14();
    Array<scalar> ubP0c_, ubP0b_;  // p before the pressure solution (ubRhoThermo correctRho(p - p0))
    // Thermal radiation (buoyant solvers; null without a model).
    std::unique_ptr<Radiation> radiation_;
    // fireFoam: radiation->correct() before the energy equation (the
    // buoyant solvers correct it after thermo.correct()).
    bool radiationBeforeEnergy_ = false;
    // OpenFOAM 13's radiation fvModel: corrected inside the energy
    // equation's assembly, after the energy conditions (and the coupled
    // wall temperatures they evaluate) are updated.
    bool radiationInEnergy_ = false;
    io::FieldData rhoData_;
    bool rhoFromFile_ = false;
    bool writePhi_ = true;  // rhoCentralFoam does not write phi
    bool writeRho_ = true;  // sonicFoam does not write rho
    std::unique_ptr<fv::volScalarField> rho_, K_, dpdt_;
    // Old-time levels (transient runs).
    TimeLevels<scalar> rho0_, K0_, he0_, p0_, psi0_;
    // T's old level, kept (and written as T_0) after a restart that read p_0:
    // v1912 to v2606 make T's old levels with the thermo's then.
    TimeLevels<scalar> T0_;
    // reactingFoam's pressure corrector (pEqn.H of v1912 reactingFoam):
    // phiHbyA = flux(rho*HbyA), fvm::ddt(psi, p), rhoEqn after the solve.
    bool legacyPressure_ = false;
    // XiFoam's variant of it: no p.relax, pressure limits or rho =
    // thermo.rho() at its end.
    bool xiPressure_ = false;
    // The engine solvers' UEqn has no relax().
    bool momentumRelax_ = true;

    // ---- engine solvers (coldEngineFoam, XiEngineFoam; src/solvers/engine.cpp)
    // layeredEngineMesh::move(): moves the points (the flux is left as it
    // is); logs deltaZ, clearance and piston speed.
    void moveEngineMesh();
    // engineTime::theta(): the time in user units (crank-angle degrees).
    double engineTheta() const { return time_->value() * time_->userTimeScale(); }
    // startSummary.H / logSummary.H: logSummary.<start>.dat with the mean p,
    // T, u' (and 1 - mean b with `b`).
    void openEngineSummary(bool withB);
    void writeEngineSummary(const fv::volScalarField* b);
    std::unique_ptr<std::ofstream> engineSummary_;
    // Face weights of the energy convection (a multivariate scheme); null:
    // the div(phi,he) scheme.
    const Array<scalar>* heConvectionWeights_ = nullptr;
    // ... or its own scheme of a multivariateIndependent scheme.
    const fv::DivScheme* heConvectionScheme_ = nullptr;
    // Species (setupSpecies): the inert specie (-1: no species transport),
    // the chemistry and combustion model settings, PaSR / EDC's reacting
    // fraction kappa ("<model>:kappa", written), the species' multivariate
    // convection weights and the heat release Qdot.
    // Species diffusivity: muEff (reactingFoam) or alphaEff (fireFoam).
    bool alphaEffDiffusion_ = false;
    // OpenFOAM 13's linearViscousStress: div(interpolate(rho nuEff) (Sf &
    // interpolate(dev2(T(grad U))))) (v1912 interpolates the product). Set
    // by the solvers validated against OpenFOAM 13 itself.
    bool foundationStress_ = false;
    bool isothermal_ = false;  // OpenFOAM 13 isothermalFluid: no energy equation
    // OpenFOAM 13 fluid pressure work: fvc::div(phi, p/rho) for e.
    bool foundationPressureWork_ = false;
    // OpenFOAM 13 fluid: alphat from nut at the start of each PIMPLE
    // iteration instead of after the turbulence correction.
    bool alphatAtPredict_ = false;
    // OpenFOAM 13/14: alphat kept as read through the start-time function
    // objects; solvers that do not predict it set it before the first step.
    bool alphatAsRead_ = false;
    void functionObjectsStarted() override {
        if (alphatAsRead_ && !alphatAtPredict_ && alphat_) updateAlphat();
        alphatAsRead_ = false;
    }
    mutable std::unique_ptr<fv::volScalarField> nuThermo13_;
    label inert_ = -1;
    std::unique_ptr<thermo::Chemistry> chemistry_;
    thermo::ChemistrySettings chem_;
    std::unique_ptr<fv::volScalarField> kappa_;
    Array<scalar> mvWeights_;
    // multivariateIndependent: one scheme per specie, then the energy.
    std::vector<fv::DivScheme> mvIndependent_;
    std::unique_ptr<fv::volScalarField> Qdot_;
    io::FieldData QdotData_;
    bool QdotFromFile_ = false;
    TimeLevels<Vec3> U0_;
    // The old velocity's processor values are not the neighbours' cells
    // (OpenFOAM 13/14: a constraint changed the cells without an update).
    bool U0Held_ = false;
    // The same for the old-old level (backward, Crank-Nicolson).
    bool U00Held_ = false;
    // Crank-Nicolson's ddtCorrDdt0(rho,U) on the ghost cells, once U was held.
    Array<Vec3> cnUGhost_;
    long long cnUGhostStep_ = -1;
    bool cnUGhostSet_ = false;
    Array<scalar> phi0_, phi00_;
    bool hasPhi0_ = false, hasPhi00_ = false;
    // Crank-Nicolson flux correction on a moving mesh: OpenFOAM's
    // ddtCorrDdt0(rhoUf) (the face momentum's own time derivative).
    Array<Vec3> cnRhoUf_;
    Array<scalar> divRhoU_;     // moving mesh with correctPhi
    bool writeDivRhoU_ = true;  // false: divrhoU is not a written field (rhoCentralDyMFoam, sonicDyMFoam)
    // overBuoyantPimpleDyMFoam v2412 solves pcorr without the overset rows
    // (mesh.fvMesh::solve; the overset patches zero gradient).
    bool pcorrOversetRows_ = true;
    bool divRhoUMapped_ = false;  // rebuilt after a refinement: divRhoU_ of the old mesh, mapped
    // Previous iterates (field relaxation).
    Array<scalar> rhoPrevC_, rhoPrevB_, pPrevB_;
    // The thermodynamic pressure's previous iterate (buoyant; OpenFOAM 13's p.relax()).
    Array<scalar> ptPrevC_, ptPrevB_;
    void relaxRhoField(bool final);        // OpenFOAM 13 rho.relax() (buoyant)
    void relaxThermoPressure(bool final);  // OpenFOAM 13 p.relax() (buoyant)
    // pressureControl.
    bool limitMaxP_ = false, limitMinP_ = false;
    scalar pMax_ = 0, pMin_ = 0;
    // PIMPLE rhoMin / rhoMax (heRhoThermo density clipping).
    scalar rhoMin_ = 0, rhoMax_ = 0;
    scalar initialMass_ = 0;
    bool transonic_ = false;
    // Turbulent thermal diffusivity (RAS models): alphat field, model Prt,
    // and Prt per boundary face of compressible::alphatWallFunction
    // patches (0 elsewhere).
    io::FieldData alphatData_;
    std::unique_ptr<fv::volScalarField> alphat_;
    std::function<void()> beforeEnergy_;
    std::function<void(fv::fvScalarMatrix&&)> energySink_;
    std::function<void(std::vector<io::FieldData>&)> extraWrite_;
    // thermalBaffle1D patches of T (null when there are none).
    std::unique_ptr<ThermalBaffles1D> baffles_;
    // The thermalBaffle region model on T (null when there is none).
    std::unique_ptr<ThermalBaffleRegion> baffleRegion_;
    scalar Prt_ = 1;
    // OpenFOAM 13 nonUnityLewisEddyDiffusivity's Sct (0: unity Lewis).
    scalar Sct_ = 0;
    // OpenFOAM 13 eddyDiffusivity / Fourier / nonUnityLewisEddyDiffusivity:
    // divq = -fvc::laplacian(kappaEff, T) - fvm::laplacianCorrection(alphaEff, he).
    bool temperatureHeatFlux_ = false;
    // Cp at the last thermo correct (nonUnityLewisEddyDiffusivity).
    Array<scalar> thermoCpCells_, thermoCpBoundary_;
    bool keepThermoCp_ = false;
    Array<scalar> alphatWallPrt_;
    // compressible::alphatJayatillekeWallFunction patches and their
    // coefficients; near-wall distance of the boundary faces.
    std::vector<JayatillekePatch> jayatilleke_;
    Array<scalar> wallY_, yPlusB_;
    std::vector<AlphatFilmPatch> alphatFilm_;
    Array<scalar> wallMass_;
};

class RhoSimpleSolver : public CompressibleSolver {
public:
    RhoSimpleSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    virtual void iterate();
    bool converged() const;

protected:
    // overset: the overset variant (overRhoSimpleFoam; the mesh of a
    // dynamicOversetFvMesh moves once at the start).
    RhoSimpleSolver(const std::string& caseDir, std::ostream& log, bool overset);
};

// overRhoSimpleFoam: rhoSimpleFoam on overset meshes (inverseDistance or
// cellVolumeWeight stencils; the mesh is updated once, at the start).
class OverRhoSimpleSolver : public RhoSimpleSolver {
public:
    OverRhoSimpleSolver(const std::string& caseDir, std::ostream& log);
    ~OverRhoSimpleSolver() override;
    void iterate() override;
    // Public for nvcc device lambdas.
    void correctPressureOverset(fv::fvVectorMatrix& UEqn, label nNonOrthCorr);
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::shared_ptr<fv::Overset> overset_;
    Array<scalar> cellMask_, interpolatedCells_, faceMask_;
};

// rhoPorousSimpleFoam: rhoSimpleFoam with the porosity zones of
// constant/porosityProperties added to the relaxed momentum equation
// (pressure-explicit porosity, nUCorrectors 0) and its own pressure
// equation: phiHbyA = flux(rho HbyA), laplacian(rho rAU, p) == div(phiHbyA),
// no flux constraint on fixedFluxPressure, p relaxed before the velocity
// correction, rho relaxed always.
class RhoPorousSimpleSolver : public RhoSimpleSolver {
public:
    RhoPorousSimpleSolver(const std::string& caseDir, std::ostream& log);
    ~RhoPorousSimpleSolver() override;
    void iterate() override;
    void addMomentumResistance(fv::fvVectorMatrix& UEqn) override;
    // pEqn.H of rhoPorousSimpleFoam (public for nvcc device lambdas).
    void correctPressurePorous(fv::fvVectorMatrix& UEqn, label nNonOrthCorr);
    // Pressure-implicit porosity: U = trTU & (H - grad p), nUCorr times.
    void correctVelocityImplicit(fv::fvVectorMatrix& UEqn);

private:
    bool implicit_ = false;  // pressure-implicit porosity (nUCorrectors > 0)
    label nUCorr_ = 0;
    Array<Tensor> TU_;                          // I*A + resistance, per cell
    std::unique_ptr<fv::volTensorField> trTU_;  // inv(TU) (boundary: inv(I*A))
    std::unique_ptr<fv::OptionsHost> porosityHost_;
    io::Dictionary porosityDict_;
    std::vector<std::unique_ptr<fv::FvOption>> zones_;
};

class RhoPimpleSolver : public CompressibleSolver {
public:
    RhoPimpleSolver(const std::string& caseDir, std::ostream& log);
    // overset: the overset variant (overRhoPimpleDyMFoam).
    RhoPimpleSolver(const std::string& caseDir, std::ostream& log, bool overset);
    int run() override;
    void step();

protected:
    // co: the Courant number just computed for this time step.
    void setDeltaT(bool initial, scalar co);
    // The transonic pressure equation is not available on moving meshes.
    void refuseTransonicMotion() const;
};

// overRhoPimpleDyMFoam: rhoPimpleFoam on moving overset meshes
// (inverseDistance or cellVolumeWeight stencils; laminar, kEpsilon and realizableKE).
class OverRhoPimpleSolver : public RhoPimpleSolver {
public:
    OverRhoPimpleSolver(const std::string& caseDir, std::ostream& log);
    ~OverRhoPimpleSolver() override;
    int run() override;
    void stepOverset();
    // Public for nvcc device lambdas.
    void updateOverset(bool correctPhi);
    void solveContinuityOverset(bool finalIter);
    void correctPressureOverset(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o, bool ddtCorr);
    void courantNumberOverset(scalar& meanCo, scalar& maxCo) const;
    Array<scalar> faceMask(const Array<scalar>& cellMask) const;
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::shared_ptr<fv::Overset> overset_;
    Array<scalar> cellMask_, cellMaskOld_, interpolatedCells_;
    bool masksSet_ = false;
    io::FieldData dpdtData_;
};

// sonicFoam: transient PIMPLE for trans-sonic and supersonic gas flow, in
// internal energy with psiThermo. The continuity equation is solved once at
// the start of each time step, and the pressure equation is always in the
// transonic form ddt(psi, p) + div(phid, p) - laplacian(rho rAU, p) with
// phid = interpolate(psi)*(flux(HbyA) + rhorAUf ddtCorr / interpolate(rho)),
// without pressure limits, relaxation or flux constraints. The time step
// is fixed (sonicFoam never adjusts it) and rho is not written.
class SonicSolver : public CompressibleSolver {
public:
    // movingMesh: sonicDyMFoam (the mesh of a dynamicMeshDict moves).
    SonicSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    int run() override;
    void step();
    // pEqn.H of sonicFoam (public for nvcc device lambdas).
    void correctPressureSonic(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);

private:
    // Old level of psi, created by its first use in the pressure equation
    // (OpenFOAM's psi.oldTime(): in the first step that is psi after the
    // first energy equation).
    TimeLevels<scalar> psi0_;
    bool dynamicMesh_ = false;  // sonicDyMFoam
};

// sonicDyMFoam: sonicFoam on a moving mesh (correctPhi, rhoUf, the time
// step adjusted from the Courant number).
class SonicDyMSolver : public SonicSolver {
public:
    SonicDyMSolver(const std::string& caseDir, std::ostream& log) : SonicSolver(caseDir, log, true) {}
};

// rhoPimpleAdiabaticFoam: transient PIMPLE for weakly compressible, low Mach
// number aeroacoustics. The energy is algebraic (isentropic): T = T0
// (p/p0)^((gamma - 1)/gamma) with T0, p0 from the equation of state
// dictionary, psi = 1/((Cp - Cv) T), and the pressure equation
// ddt(psi, p) + div(phiHbyA) - laplacian(rhorAUf, p) = 0 uses a Rhie-Chow
// face velocity from interpolated rho, U and grad(p) (rhorAUf =
// interpolate(rho)/interpolate(A)) with the ddtCorr of the volumetric flux
// phiByRho = phi/interpolate(rho), which is also written.
class RhoPimpleAdiabaticSolver : public CompressibleSolver {
public:
    RhoPimpleAdiabaticSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void step();
    // pEqn.H and EEqn.H of rhoPimpleAdiabaticFoam (public for nvcc device
    // lambdas).
    void correctPressureAdiabatic(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    void solveAdiabaticEnergy(bool finalIter);
    // Start-up phi = (interpolate(rho)*interpolate(U)) & Sf and phiByRho =
    // phi/interpolate(rho), each unless read (the constructor's).
    void initAdiabaticFluxes();
    void psiFromT(const Array<scalar>& T, const Array<scalar>& Cp, const Array<scalar>& Cv, Array<scalar>& psi);
    // fvc::ddtCorr(U, phiByRho), added to phiHbyA multiplied by rhorAUf*rhof.
    void addDdtCorrPhiByRho(const fv::surfaceScalarField& rhorAUf, const fv::surfaceScalarField& rhof,
                            fv::surfaceScalarField& phiHbyA);
    // psi = 1/((Cp - Cv) T) from Cp and Cv on cells and boundary faces.
    void updatePsi(const Array<scalar>& CpC, const Array<scalar>& CpB, const Array<scalar>& CvC,
                   const Array<scalar>& CvB);
    // Cp and Cv on cells and boundary faces at the current p and T.
    void heatCapacities(Array<scalar>& CpC, Array<scalar>& CpB, Array<scalar>& CvC, Array<scalar>& CvB) const;

protected:
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    scalar T0_ = 0, p0Eos_ = 0;
    std::unique_ptr<fv::volScalarField> psiA_;
    Array<scalar> psiA0_, psiA00_;  // old levels (both set at the start)
    // T at the start of the step (OpenFOAM's T.oldTime(), written as T_0;
    // a restart reads it for psi's old levels)
    Array<scalar> TOldC_, TOldB_;
    bool hasTOld_ = false;
    std::unique_ptr<fv::surfaceScalarField> phiByRho_;
    Array<scalar> pbr0_, pbr00_;  // old levels of phiByRho
    bool hasPbr0_ = false, hasPbr00_ = false;
    // Previous iterates of U and phiByRho (fvc::alphaCorr).
    Array<Vec3> UPrevC_, UPrevB_;
    Array<scalar> pbrPrev_;
};

// thermoFoam: energy transport and thermodynamics on a frozen flow field.
// U, phi, rho and K keep their start values, alphat its stored values.
class ThermoSolver : public CompressibleSolver {
public:
    ThermoSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
};

}  // namespace vela::solvers
