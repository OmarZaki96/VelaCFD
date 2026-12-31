// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two compressible, non-isothermal, immiscible fluids with a volume-of-fluid
// interface (OpenFOAM compressibleInterFoam), on a static mesh:
//
//  * each phase has its own thermo (constant/thermophysicalProperties.<phase>,
//    heRhoThermo), evaluated at the mixture temperature T;
//  * the phase fraction is transported as in interFoam, plus the
//    compressibility sources Sp, Su and alpha1 div(phi) (alphaSuSp.H) from
//    the dilatation dgdt of the last pressure corrector;
//  * momentum on the mixture density with the continuity error removed, a
//    temperature equation with the pressure work and kinetic energy terms,
//    and a p_rgh equation that adds each phase's compressibility.
//
// The interFoam pieces (alpha transport, interface, surface tension,
// gravity) are inherited; see docs/multiphase.md.

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/iso_advection.hpp"
#include "vela/solvers/inter.hpp"
#include "vela/solvers/surface_film.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class CompressibleInterSolver : public InterSolver {
public:
    // movingMesh: compressibleInterDyMFoam (the mesh of a dynamicMeshDict
    // moves; its own alpha sources and pressure equation).
    // isoAdvector: OpenFOAM v2412's compressibleInterIsoFoam (the phase
    // fraction advected geometrically with the compressibility sources,
    // isoAlpha or gradAlpha reconstruction, a face velocity Uf for
    // ddtCorr, no contErr p term in the temperature equation). Static
    // meshes, serial.
    // `region`: a compressibleVoF region of an OpenFOAM 13 foamMultiRun
    // case, driven by the multi-region solver through the stages below.
    // overset: overCompressibleInterDyMFoam (OpenFOAM v2412), the static
    // forms on a moving overset mesh (OverCompressibleInterSolver).
    CompressibleInterSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false,
                            bool isoAdvector = false, const std::string& region = {}, bool overset = false);
    ~CompressibleInterSolver() override;

    void step() override;

    // The stages of a time step, in foamMultiRun's order (step() runs them
    // for each outer corrector): the start of the step, then per outer
    // corrector the phase fraction and continuity errors (prePredictor),
    // the momentum predictor, the temperature equation (repeated for
    // foamMultiRun's nEnergyCorrectors), the pressure correctors and the
    // turbulence.
    void beginStepStage();
    void prePredictorStage(label outer, bool finalIter);
    void momentumPredictorStage(bool finalIter);
    void thermophysicalPredictorStage(bool finalIter);
    void pressureCorrectorStage(bool finalIter);
    void transportCorrectorStage(bool finalIter);
    // Called before the temperature equation is assembled (the coupled
    // walls of a multi-region case).
    void setBeforeEnergy(std::function<void()> f) { beforeEnergy_ = std::move(f); }
    // OpenFOAM 13 kappaEff(patchi) on all boundary faces: sum alpha_i
    // (kappa_i + rho_i Cp_i nut).
    void kappaEffBoundary(Array<scalar>& out) const;
    void writeRegionFields();
    // OpenFOAM 13 VoFClouds fvModel (a foamMultiRun compressibleVoF
    // region): Lagrangian clouds on the carrier phase's thermo (its rho,
    // mu, T, Cp and kappa) and the mixture velocity, evolved once per time
    // step (fvModels.correct). Uncoupled clouds only for now.
    lagrangian::KinematicCloud* foundationCloud();
    void evolveFoundationCloud();
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override;
    // What a foamMultiRun region does not support yet (refused).
    void refuseInMultiRun(const std::string& region) const;
    using IncompressibleSolver::regionIncrementTime;
    fv::volScalarField& temperature() { return *T_; }
    const io::FieldData& temperatureData() const { return Tdata_; }
    const thermo::FluidThermo& thermoOf(int phase) const { return phase == 1 ? *thermo1_ : *thermo2_; }
    // Courant numbers of the flow and the interface (the time-step limits).
    void courantNumbers(scalar& mean, scalar& co, scalar& alphaMean, scalar& alphaCo) const {
        courantNumber(mean, co);
        alphaCourantNumber(alphaMean, alphaCo);
    }

    const fv::volScalarField& T() const { return *T_; }
    const thermo::FluidThermo& thermo1() const { return *thermo1_; }
    const thermo::FluidThermo& thermo2() const { return *thermo2_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // rho = alpha1 rho1 + alpha2 rho2 on cells and boundary faces.
    void updateRho() override;
    // The interface only: the mixture viscosity is formed for the momentum
    // equation from the phases' thermo.
    void correctMixture() override;
    void correctPhiAfterMotion() override;
    bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                      Array<scalar>& divU) override;
    // rhoPhi = alphaPhi10 (rho1f - rho2f) + phiRho rho2f.
    void rhoPhiFromAlphaFlux(const fv::surfaceScalarField& phiRho) override;
    // contErr = ddt(rho) + div(rhoPhi), after the phase fraction.
    void continuityError();
    // nu = mu/rho with mu = alpha1 mu1 + alpha2 mu2 (the laminar stress).
    void updateViscosity();
    // TEqn.H, then the phases' thermo at the new temperature.
    void solveTemperature(bool finalIter);
    // compressibleInterIsoFoam: compressibleAlphaEqnSubCycle.H and its
    // alphaEqn.H (isoAdvection::advect(Sp, Su + divU min(alpha1, 1))).
    void solveIsoAlpha(bool firstIter, bool multipleOuter);
    void isoAlphaEqn(scalar dt);
    // pEqn.H.
    void correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // K = |U|^2/2.
    void updateKineticEnergy();
    // createFields.H.
    void initCompressibleFields();
    // One phase's part of the p_rgh equation (p_rghEqnComp): the diagonal
    // and source per cell, with pos(alpha) applied.
    void phaseCompressibility(int phase, Array<scalar>& diag, Array<scalar>& source);
    // compressibleInterDyMFoam's form: ddt(rho) + psi correction(fvm::ddt(
    // p_rgh)) + div(phi, rho) - Sp(div(phi), rho), unscaled.
    void phaseCompressibilityDyM(int phase, Array<scalar>& diag, Array<scalar>& source);
    // Start of a compressibleInterDyMFoam step, before the mesh moves:
    // divU = div(absolute(phi)) (CorrectPhi's) and divUp =
    // div(absolute(phi), p) (TEqn's), on the old mesh.
    void storeDyMDivergences();
    void dyMDivergences(Array<scalar>& divU, Array<scalar>& divUp) const;
    // fvc::div(phi) inside the alpha sub-cycles: divided by the sub-cycle
    // volumes on a moving mesh.
    void divSubCycle(const fv::surfaceScalarField& phi, Array<scalar>& out) const;
    // M & p_rgh for a diagonal matrix: (source - diag p_rgh)/(-V).
    void diagonalAction(const Array<scalar>& diag, const Array<scalar>& source, Array<scalar>& out) const;
    // Turbulence (compressibleInterPhaseTransportModel, mixture form): a
    // compressible model on the mixture density, viscosity and rhoPhi.
    // fvm::ddt(rho, psi) of its equations, Euler.
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;
    // alphat = rho nut/Prt (alphatWallFunction faces with their own Prt).
    void updateAlphat();
    void correctTurbulence(bool finalIter);
    // simulationType twoPhaseTransport (compressibleInterPhaseTransportModel
    // with a model per phase, constant/turbulenceProperties.<phase>):
    // laminar Stokes or Maxwell (viscoelastic) phases on the phase's
    // alpha, density and alphaRhoPhi.
    bool addPhaseStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU) override;
    // alphaRhoPhi of each phase: interpolate(rho_1) alphaPhi10 and
    // interpolate(rho_2) (phi - alphaPhi10), after the phase fraction on
    // the internal faces (all faces at construction).
    void correctPhasePhi();
    // The phases' models: the Maxwell stress equations.
    void correctPhaseTransport(bool finalIter);
    // Old-time levels at the step start (sigma, the phase fraction).
    void phaseTransportStepStart();
    void phaseTransportWriteData(std::vector<io::FieldData>& data) const;
    struct PhaseTransport;

    // OpenFOAM Foundation (13) compressibleVoF (foamRun solver
    // compressibleVoF; constant/phaseProperties and
    // physicalProperties.<phase>). Its differences from compressibleInterFoam:
    //  * after the phase fraction (prePredictor) each phase's mass flux
    //    alphaRhoPhi_i = interpolate(rho_i) alphaPhi_i, rhoPhi their sum,
    //    and the continuity errors contErr_i = ddt(alpha_i, rho_i) +
    //    div(alphaRhoPhi_i) (the momentum equation removes their sum);
    //  * the temperature equation (thermophysicalPredictor):
    //    correction(sum Cv_i (ddt(alpha_i, rho_i, T) + div(alphaRhoPhi_i, T)
    //    - Sp(contErr_i, T))) + sum (ddt(alpha_i, rho_i, e_i) +
    //    div(alphaRhoPhi_i, e_i) - contErr_i e_i) - laplacian(kappaEff, T)
    //    + [div(phi, p) + ddt(rho, K) + div(rhoPhi, K) - (contErr_1 +
    //    contErr_2) K | p div(phi)] = 0, kappaEff = sum alpha_i kappa_i, Cv
    //    and kappa of each phase as its last thermo update left them;
    //  * the pressure: pos(alpha) is alpha > 0, p = p_rgh + rho gh + pRef
    //    with the `bound` fvConstraint on p (no pMin), and p_rgh again from
    //    p after the densities follow the pressure.
    void foundationPrePredictor();
    void solveTemperatureFoundation(bool finalIter);
    // Cv and kappa of each phase at the state of its thermo now.
    void storeFoundationThermoFields();
    // Foam::bound(p, pBound_).
    void sigmaValues(Array<scalar>& cells, Array<scalar>& boundary) const override;
    void boundPressure();

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void snapshotExtraData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* densityField() const override { return rho_.get(); }
    const fv::volScalarField* dynamicViscosityField() const override { return mu_.get(); }
    // The model forms nu = mu/rho itself, from the current density.
    const fv::volScalarField* laminarViscosityField() const override { return nullptr; }
    const fv::surfaceScalarField& turbulenceFlux() const override { return *rhoPhi_; }

    // overCompressibleInterDyMFoam: the masked Courant numbers and the
    // fields interpolated after the motion.
    void courantNumber(scalar& mean, scalar& max) const override;
    void alphaCourantNumber(scalar& mean, scalar& max) const override;
    void interpolateOversetFields() override;

public:  // (they hold extended device lambdas, which nvcc refuses in protected members)
    // v2412 pEqn.H after the solve: U = cellMask*(HbyA + rAU*rec), one
    // acceptor pass per operation (the plain sum without overset).
    void correctVelocityOverset(const fv::volVectorField& HbyA, const fv::volScalarField& rAU,
                                const fv::volVectorField& rec);
    // v2412 pEqn.H head: rAU = 1.0/UEqn.A(), HbyA = constrainHbyA(rAU*H),
    // phiHbyA = flux(HbyA) (no ddtCorr), phig = (surfaceTensionForce -
    // ghf snGrad(rho)) faceMask rAUf |Sf|, constrainPressure.
    PRghFluxes oversetPRghFluxes(fv::fvVectorMatrix& UEqn);
    // v2412 overset passes: (alpha1*rho1 + alpha2*rho2)*gh, and pEqn's
    // p = max(p_rgh + that, pMin), p_rgh = p - that.
    // v2412 overset: alpha_i*thermo_i.alphaEff(alphat) with its acceptor
    // passes (cells).
    void phaseAlphaEffV24(const thermo::FluidThermo& th, const scalar* phaseAlpha, Array<scalar>& out) const;
    void mixtureRhoGhV24(Array<scalar>& out) const;
    void mixtureStaticPressureV24();

protected:
    void readThermo();

    void createAlphat();
    void readPhaseTransport();
    std::vector<std::shared_ptr<PhaseTransport>> phaseTransport_;  // shared: incomplete type here

    io::FieldData Tdata_, pData_, alphatData_;
    std::unique_ptr<fv::volScalarField> T_, KE_, alphat_;
    scalar Prt_ = 1;
    Array<scalar> alphatWallPrt_;  // per boundary face, 0 where not a wall function
    Array<scalar> pAssignable_;    // per boundary face, 0 where p_rgh's value is fixed and kept
    std::unique_ptr<thermo::FluidThermo> thermo1_, thermo2_;
    scalar pMin_ = 0;
    // Per cell: the dilatation of the last pressure corrector, the
    // continuity error, and old-time values (start of the step, or, where
    // OpenFOAM first stores them during the first step, that value).
    Array<scalar> dgdt_, contErr_, Told_, KEold_, rho1Old_, rho2Old_, pRghOld_, alpha2Old_;
    // Face flux of phase 2: phi - alphaPhi1 (time-averaged over sub-cycles).
    Array<scalar> alphaPhi2_;
    long long stepCount_ = 0;
    // State of the time step's stages.
    bool stepFirst_ = false;
    label stepOuter_ = 0, stepNCorr_ = 1;
    bool stepMomentumPredictor_ = true, stepTurbFinalOnly_ = true, stepCorrectPhi_ = false, stepMoveMeshOuter_ = false;
    bool topoCorrectPhi_ = false;  // v2412: correctPhi after a refinement
    std::unique_ptr<fv::fvVectorMatrix> stepUEqn_;
    PressureCorrectorOptions stepOpts_;
    std::function<void()> beforeEnergy_;
    // compressibleInterFilmFoam: the surface film and its sources of the
    // current step (thermoSingleLayer::Srho and Sh, per cell).
    std::unique_ptr<SurfaceFilm> film_;
    bool vofMelting_ = false;  // a VoFSolidificationMeltingSource option
    bool vofDamping_ = false;  // OpenFOAM 13 compressible::VoFTurbulenceDamping
    bool porosity_ = false;    // OpenFOAM 13 porosityForce (explicitPorositySource)
    Array<scalar> filmSrho_, filmSh_;
    // compressibleInterDyMFoam: its formulation, and the divergences of
    // the start of the step.
    bool dym_ = false;
    Array<scalar> divU0_, divUp0_;
    // Rebuilt on a changed mesh: divU0 and divUp of the old mesh, mapped,
    // used by the first step instead of the new mesh's.
    bool mappedDivergences_ = false;
    // OpenFOAM Foundation compressibleVoF on a moving mesh.
    bool fdym_ = false;
    // OpenFOAM Foundation compressibleVoF (foundationPrePredictor).
    bool foundation_ = false, totalInternalEnergy_ = true;
    scalar vDotResidualAlpha_ = 1e-4, pRef_ = 0;
    bool hasPBound_ = false;
    scalar pBound_ = 0;
    std::unique_ptr<fv::surfaceScalarField> alphaRhoPhi1_, alphaRhoPhi2_;
    Array<scalar> contErr1_, contErr2_, e1Old_, e2Old_;
    Array<scalar> cv1_, cv1B_, cv2_, cv2B_, kappa1_, kappa1B_, kappa2_, kappa2B_;
    Array<scalar> cp1_, cp1B_, cp2_, cp2B_;

public:
    // Public only because these hold extended __device__ lambdas (nvcc
    // refuses them in private member functions and on private types).
    // OpenFOAM 13 compressible::VoFCavitation fvModel: the cavitation
    // model's constants (by value, for device kernels).
    using Cavitation = VoFCavitation;
    Cavitation cavitation_;
    void readCavitation(const std::vector<std::pair<std::string, std::string>>& models);
    // mDot12Alpha (m1A2, m2A1) or mDot12P (m1P, m2P), per cell, from the
    // current p, alphas and phase densities.
    void cavitationRates(bool pressure, Array<scalar>& m1, Array<scalar>& m2) const;
    // alphaSuSp: the cavitation terms of the alpha1 equation (Su, Sp start
    // from them).
    void cavitationAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp) const;
    // The p_rgh equation's source matrix sum_i sourceProxy(alpha_i, rho_i,
    // p_rgh)/rho_i: per cell diagonal and source coefficients.
    void cavitationPressureSource(Array<scalar>& diag, Array<scalar>& source) const;
    // fvModels().source(alpha_i, rho_i) & rho_i, per cell.
    void cavitationContinuity(Array<scalar>& S1, Array<scalar>& S2) const;
    // OpenFOAM 13 VoFFilmTransfer fvModel (a foamMultiRun compressibleVoF
    // region beside a film region): its coefficients, the transfer rate
    // [1/s] per cell (set once per time step by correctFilmTransfer) and
    // the film's rates over the cells' volumes (mass, energy, momentum),
    // which the multi-region solver sets before each stage.
    struct FilmTransferVoF {
        bool active = false;
        std::string patchName;
        label patch = -1;
        int phase = 1;
        double deltaFactorToFilm = 0.5, alphaToFilm = 0.1, coeff = 0.1;
        Array<scalar> rate, E, Eh;
        Array<Vec3> EU;
        // The film patch faces' owner cells, their volumes and the faces'
        // 1/|Cf - C| on the device (a static mesh), built on first use;
        // lastCells/lastFaces: each cell once, with the last of its faces
        // (whose rate it takes, as a scatter in face order gives).
        bool mapped = false;
        Array<label> cells, lastCells, lastFaces;
        Array<scalar> cellV, deltaCoeffs;
    };
    mutable FilmTransferVoF filmTransfer_;
    // OpenFOAM 14 massSource fvModels of one phase (compressibleVoF): the
    // phase continuity, alpha and p_rgh terms of S_i/V_i, the injected
    // he_i(p, T_s) in the energy equation and the work of U_s (the momentum
    // and turbulence equations take them through the fvModel itself).
    bool phaseMass_ = false;
    void phaseMassRates(Array<scalar>& m1, Array<scalar>& m2) const;
    void phaseMassAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp, bool add) const;
    void phaseMassPressureSource(Array<scalar>& diag, Array<scalar>& source, bool add) const;
    void phaseMassEnergy(Array<scalar>& rhs) const;
    void phaseMassWork(Array<scalar>& w) const;
    void mapFilmTransferPatch() const;
    void readFilmTransfer(const std::vector<std::pair<std::string, std::string>>& models);
    struct VoFCloud;
    std::shared_ptr<VoFCloud> vofCloud_;
    void readVoFClouds(const std::vector<std::pair<std::string, std::string>>& models);
    bool filmTransferActive() const { return filmTransfer_.active; }
    label filmTransferPatch() const { return filmTransfer_.patch; }
    // correct(): from the film's delta (boundary value) per film patch face.
    void correctFilmTransfer(const std::vector<scalar>& filmDelta);
    // The phase fraction and 1/|Cf - C| of the film patch faces (the film
    // side's transfer test).
    std::vector<scalar> filmTransferAlphaBoundary() const;
    std::vector<scalar> filmTransferDeltaCoeffs() const;
    // filmVoFTransfer's rates per film patch face (mapped), and this side's
    // (VoFFilmTransfer::rho/he/UTransferRate).
    void setFilmTransferRates(const std::vector<scalar>& mass, const std::vector<scalar>& energy,
                              const std::vector<Vec3>& momentum);
    void filmTransferRates(std::vector<scalar>& mass, std::vector<scalar>& energy, std::vector<Vec3>& momentum) const;
    // Its terms: alphaSuSp's Su and Sp, (source(alpha_i, rho_i) & rho_i),
    // the p_rgh source matrix, the energy source (A() and (S & e)) of the
    // transfer phase, U & (source(rho, U) & U).
    void filmTransferAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp) const;
    void filmTransferContinuity(Array<scalar>& S1, Array<scalar>& S2) const;
    void filmTransferPressureSource(Array<scalar>& diag, Array<scalar>& source) const;
    void filmTransferEnergy(Array<scalar>& A, Array<scalar>& rhs) const;
    void filmTransferWork(Array<scalar>& w) const;
    // UEqn == fvModels().source(rho, U).
    void addMomentumTerms(fv::fvVectorMatrix& UEqn) override;
    // compressibleInterIsoFoam.
    void readIsoAlphaControls();
    fv::IsoAdvection::Controls isoControls_;
    long long interfaceSurfaceStep_ = -1;  // time step of the interface surface's reconstruction
    bool writeIsoFields_ = false;  // v2412 writeFields
    std::unique_ptr<fv::IsoAdvection> isoAdv_;
    Array<scalar> isoStepAlpha_, isoStepAlphaB_;
    // compressibleInterIsoFoam: the mixture mu as of the last
    // mixture.correct() (end of the temperature equation), which the
    // isoAdvector alpha step does not refresh.
    Array<scalar> muMixI_, muMixB_;
};

// compressibleInterIsoFoam (OpenFOAM v2412).
class CompressibleInterIsoSolver : public CompressibleInterSolver {
public:
    CompressibleInterIsoSolver(const std::string& caseDir, std::ostream& log)
        : CompressibleInterSolver(caseDir, log, false, true) {}
};

// compressibleInterDyMFoam.
class CompressibleInterDyMSolver : public CompressibleInterSolver {
public:
    CompressibleInterDyMSolver(const std::string& caseDir, std::ostream& log)
        : CompressibleInterSolver(caseDir, log, true) {}
};

// overCompressibleInterDyMFoam (OpenFOAM v2412): compressibleInterFoam's
// static-mesh forms on a moving overset mesh (dynamicOversetFvMesh).
class OverCompressibleInterSolver : public CompressibleInterSolver {
public:
    OverCompressibleInterSolver(const std::string& caseDir, std::ostream& log)
        : CompressibleInterSolver(caseDir, log, false, false, {}, true) {}
};

}  // namespace vela::solvers
