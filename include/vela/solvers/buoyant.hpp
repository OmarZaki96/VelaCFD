// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Buoyant compressible solvers on p_rgh = p - rho g.h:
//   BuoyantSimpleSolver  steady SIMPLE    (buoyantSimpleFoam equivalent)
//   BuoyantPimpleSolver  transient PIMPLE (buoyantPimpleFoam equivalent)
// They share the thermophysical models, the energy equation, turbulence and
// continuity of vela/solvers/compressible.hpp, solve for p_rgh with the
// buoyancy flux -rhorAUf ghf snGrad(rho) |Sf| and add rho (U.g) to the
// energy equation. The building blocks are public so that a region of a
// multi-region solver can drive them in its own order.
#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class BuoyantSolver;
class ExternalCoupled;
// OpenFOAM 13 externalTemperature walls of a single-region fluid case: the
// mixed coefficients from the fluid's kappaEff, set before each energy
// equation as in a region of foamMultiRun (cht_multi_region.cpp).
class FoundationExternalTemperatures {
public:
    explicit FoundationExternalTemperatures(BuoyantSolver& fluid);
    ~FoundationExternalTemperatures();
    bool empty() const;
    void update(double time);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

class BuoyantSolver : public CompressibleSolver {
public:
    // `region`: a fluid region of a multi-region case (chtMultiRegion).
    // `reacting`: rhoReactingBuoyantFoam (species, combustion model,
    // reactingFoam's energy equation and its own pressure corrector).
    // movingMesh, overset: overBuoyantPimpleDyMFoam (a dynamicOversetFvMesh).
    BuoyantSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                  const std::string& region = "", bool movingMesh = false, bool overset = false,
                  bool reacting = false);
    ~BuoyantSolver() override;

    // p_rgh is p(); the thermodynamic pressure p = p_rgh + rho g.h is
    // thermoPressure().
    const fv::volScalarField& pRgh() const { return *p_; }
    // OpenFOAM 13: a fluid region without p_rgh is not buoyant (p is solved,
    // g is ignored).
    static bool foundationNonBuoyantRegion(const std::string& caseDir, const std::string& region);
    bool nonBuoyant() const { return nonBuoyant_; }
    const fv::volScalarField& gh() const { return *gh_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // pEqn.H of buoyantSimpleFoam (steady) or buoyantPimpleFoam
    // (transient): CompressibleSolver::correctPressurePRgh.
    void correctPressureBuoyant(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
        correctPressurePRgh(UEqn, o);
    }
    // EEqn.H: rho (U.g) on the right-hand side.
    void addEnergySource(fv::fvScalarMatrix& E) override;
    // Qdot and kappa of a fluid region with species.
    void addWriteData(std::vector<io::FieldData>& data) const override;
    // OpenFOAM 13 fluid's hydrostaticInitialisation (PIMPLE
    // hydrostaticInitialisation yes): ph_rgh from "0", nHydrostaticCorrectors
    // solves of laplacian(rhof, ph_rgh) == div(phig) with p and rho updated
    // from the thermo; ph_rgh is written into "0" and assigned to p_rgh.
    // Returns false when the dictionary does not ask for it.
    bool foundationHydrostaticInitialisation();

    // OpenFOAM 13 clouds fvModel in a multicomponentFluid region: the cloud
    // "cloud" of constant/<region>/cloudProperties. setUp once; evolve is
    // clouds::correct (once per time step, before the predictors); write
    // into <time>/<region>.
    void setUpFoundationCloud();
    lagrangian::KinematicCloud* foundationCloud();
    void evolveFoundationCloud();
    void writeFoundationCloud(const std::string& regionTimeDir) const;
    // A coupled region cloud's sources (the clouds fvModel's addSup, explicit
    // schemes): SU(U) in the momentum, Sh(he) in the energy, SYi in the
    // species; V Srho (null without a coupled cloud) in rhoEqn and the p_rgh
    // equation.
    void addMomentumSource(fv::fvVectorMatrix& UEqn) override;
    void addSpecieReactionRate(fv::fvScalarMatrix& eqn, label specie) override;
    const scalar* regionCloudRhoSource() const;
    bool regionCloudCoupled() const;
    // rho (U.g) and the coupled region cloud's Sh(he).
    void addCloudEnergySource(fv::fvScalarMatrix& E);
    // OpenFOAM 13 parcelCloud fvModel (the Lagrangian library's coupled
    // parcel cloud) in a single-region fluid case: solved at the start of
    // the time step (its correct, before the first PIMPLE iteration's
    // continuity); its momentum source enters every UEqn; written with the
    // fields.
    void setUpParcelCloud(const std::string& name);
    void evolveParcelCloud();
    void writeParcelCloud() const;
    void clearParcelCloudSource();
    bool hasParcelCloud() const { return parcelCloud_ != nullptr; }

    // OpenFOAM 13 foamMultiRun stages of one outer corrector (transient)
    // or iteration (steady, its PIMPLE loop in SIMPLE mode): transport
    // predictor (alphat from nut), momentum predictor, energy (and
    // species), pressure corrector (with turbulence).
    void foundationTransportPredict(bool firstOuter);
    // OpenFOAM 13/14 PIMPLE `flow` (default on): off solves only the
    // thermophysics of the region (no momentum, pressure or turbulence).
    bool foundationFlow() const;
    void foundationMomentum(bool final);
    void foundationEnergy(bool final);
    void foundationPressure(bool final, bool turbulence);

    // (public: CUDA device lambdas need a public enclosing function)
    void syncWaveZeta();

protected:
    std::unique_ptr<fv::fvVectorMatrix> stageUEqn_;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override;
    struct RegionCloud;
    std::shared_ptr<RegionCloud> regionCloud_;
    struct ParcelCloud;
    std::shared_ptr<ParcelCloud> parcelCloud_;
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    bool reacting_ = false;
    bool nonBuoyant_ = false;
    bool qrRegistered_ = false;  // qr added to the field registry
    // An OpenFOAM 13 multicomponentFluid region (foamMultiRun).
    bool foundationMulticomponent_ = false;
    io::FieldData phRghData_;
    std::unique_ptr<fv::volScalarField> phRgh_;
    // zeta of waveSurfacePressure conditions on p_rgh (OpenFOAM 13/14
    // isothermalFluid): a registered field (surfaceFieldValue samples it),
    // read if present, written, its patch values from the conditions.
    std::unique_ptr<fv::volVectorField> waveZeta_;
    io::FieldData waveZetaData_;
    bool waveZetaFromFile_ = false;
    void setUpWaveZeta();
    std::unique_ptr<FoundationExternalTemperatures> externalTemperatures_;
    // OpenFOAM 13 externalCoupledTemperature conditions that exchange their
    // values themselves (one per commsDir and file), before the energy
    // equation once per time step.
    std::vector<std::unique_ptr<ExternalCoupled>> conditionCouplings_;
    long long lastConditionCoupling_ = -1;
    void setupConditionCouplings();

public:
    // The wall heat flux alphaEff snGrad(he) on patch patchi.
    void wallHeatFlux(label patchi, std::vector<scalar>& q) const;
};

class BuoyantSimpleSolver : public BuoyantSolver {
public:
    BuoyantSimpleSolver(const std::string& caseDir, std::ostream& log, const std::string& region = "");
    int run() override;
    void iterate();
    // iterate() in two halves (v2412 chtMultiRegionSimpleFoam with
    // implicitly coupled energies solves the energy of all regions between
    // them): momentum and energy, then the pressure corrector and turbulence.
    void iterateBeforePressure();
    void iteratePressure();
    bool converged() const { return simpleConverged(); }
};

class BuoyantPimpleSolver : public BuoyantSolver {
public:
    // foamMultiRun moveMesh (first outer corrector): the region's mesh
    // moves and its couples are stitched again, then correctPhi.
    void foundationMoveMesh(bool final);
    BuoyantPimpleSolver(const std::string& caseDir, std::ostream& log, const std::string& region = "",
                        bool movingMesh = false, bool overset = false, bool reacting = false);
    int run() override;
    void step();
    // Pieces of step() (chtMultiRegionFoam drives them per region): the
    // old levels, one outer corrector (momentum, energy, pressure
    // correctors, optionally turbulence).
    void beginStep();
    void outerCorrector(bool final, bool turbulence);
    // outerCorrector in two halves (momentum, species and energy; then the
    // pressure correctors and turbulence).
    void outerCorrectorBeforePressure(bool final);
    void outerCorrectorPressure(bool final, bool turbulence);

private:
    // OpenFOAM 13 fluid/isothermalFluid on its own (not a foamMultiRun
    // region) with a dynamicMeshDict mover: the mesh moves at the start of
    // the first PIMPLE iteration of each step.
    bool singleRegionMotion_ = false;
    // step() has stored the first outer iteration's previous iterates
    // (OpenFOAM 13: before rhoEqn).
    bool prevIterStored_ = false;
};

// OpenFOAM 13 fluid/isothermalFluid with a dynamicMeshDict mover.
class FoundationMovingBuoyantPimpleSolver : public BuoyantPimpleSolver {
public:
    FoundationMovingBuoyantPimpleSolver(const std::string& caseDir, std::ostream& log)
        : BuoyantPimpleSolver(caseDir, log, "", true) {}
};

// rhoReactingBuoyantFoam: reactingFoam (heRhoThermo, species with one
// multivariate convection scheme shared with the energy, combustion model)
// with buoyantPimpleFoam's p_rgh momentum and pressure equations, without
// a pressure reference, pressure limits or rho bounds.
class RhoReactingBuoyantSolver : public BuoyantPimpleSolver {
public:
    RhoReactingBuoyantSolver(const std::string& caseDir, std::ostream& log)
        : BuoyantPimpleSolver(caseDir, log, "", false, false, true) {}
};

// overBuoyantPimpleDyMFoam: buoyantPimpleFoam on overset meshes
// (dynamicOversetFvMesh with a solid-body motion). Each step the mesh moves,
// the stencil is recomputed and every field interpolated in its interpolated
// cells; hole cells are masked out of U, rhoUf and the fluxes; the pressure
// corrector interpolates rAU, masks the ddtCorr flux by the old face mask
// and U by the cell mask (src/solvers/over_buoyant.cpp).
class OverBuoyantPimpleSolver : public BuoyantPimpleSolver {
public:
    OverBuoyantPimpleSolver(const std::string& caseDir, std::ostream& log);
    ~OverBuoyantPimpleSolver() override;
    int run() override;

    // Building blocks (public: nvcc's device lambdas).
    void stepOverset();
    // mesh.update() and the masking that follows it.
    void updateOverset(bool correctPhi);
    // rhoEqn.H with the overset rows.
    void solveContinuityOverset(bool finalIter);
    void correctPressureOverset(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o, bool ddtCorr);
    // localMin(cellMask) on the faces.
    Array<scalar> faceMask(const Array<scalar>& cellMask) const;
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::shared_ptr<fv::Overset> overset_;
    Array<scalar> cellMask_, cellMaskOld_, interpolatedCells_;
    bool masksSet_ = false;
    io::FieldData dpdtData_;
};

}  // namespace vela::solvers
