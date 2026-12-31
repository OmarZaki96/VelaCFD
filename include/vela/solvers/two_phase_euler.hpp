// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two compressible phases, one of them dispersed in the other, each with its
// own velocity, temperature and thermo (OpenFOAM twoPhaseEulerFoam), on a
// static mesh:
//
//  * the fraction alpha.<phase1> by explicit MULES on the mixture flux and
//    the relative flux phi1 - phi2, with the compressibility sources of the
//    last pressure corrector (dgdt);
//  * one momentum equation per phase with the interphase drag (implicit
//    part on the diagonal, the rest in the partial-elimination corrector),
//    virtual mass and the phase stresses; no momentum predictor;
//  * one internal-energy equation per phase with the interphase heat
//    transfer;
//  * a p_rgh equation on the phase-fraction-weighted fluxes with each
//    phase's compressibility, then the partial-elimination flux and
//    velocity correctors.
//
// Interfacial models are blended between the "1 in 2", "2 in 1" and
// segregated regimes by the phase fractions. See docs/multiphase.md for the
// models implemented.

#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/fv/mules.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/thermo/chemistry.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::fv {
class FixedMultiPhaseHeatFluxPatchField;
}

namespace vela::solvers {

// 1/deltaT of the time derivatives: the uniform value, or with local time
// stepping (ddtSchemes localEuler) the per-cell field rDeltaT (its boundary
// values on the boundary faces). Its members stay out of line on the
// device (VELA_NOINLINE).
struct RDt {
    scalar s = 0;
    const scalar* c = nullptr;
    const scalar* b = nullptr;
    VELA_HD VELA_NOINLINE scalar operator[](label i) const { return c ? c[i] : s; }
    VELA_HD VELA_NOINLINE scalar operator()(label k, bool bf) const { return c ? (bf ? b[k] : c[k]) : s; }
    // byDt(x): x rDeltaT (local) or x/deltaT.
    VELA_HD VELA_NOINLINE scalar byDt(scalar x, label k, bool bf = false) const {
        return c ? (bf ? b[k] : c[k]) * x : x / dt;
    }
    scalar dt = 1;
};

class TwoPhaseEulerSolver : public IncompressibleSolver {
public:
    // region: a fluid region of a chtMultiRegionTwoPhaseEulerFoam case
    // (files in the region's directories; the multi-region solver drives the
    // time loop).
    TwoPhaseEulerSolver(const std::string& caseDir, std::ostream& log, const std::string& region = {});
    ~TwoPhaseEulerSolver() override;

    int run() override;
    // One time step (all outer and pressure correctors), after the time
    // increment.
    void step();
    // The parts of a step, for the multi-region solver: the step's start
    // (old-time levels), and one outer corrector with the region's PIMPLE
    // settings (chtMultiRegionTwoPhaseEulerFoam corrects the turbulence
    // after every outer corrector).
    void beginStep();
    void outerCorrector(bool finalIter);
    void setTurbulenceEveryOuter(bool on) { turbulenceEveryOuter_ = on; }
    // Called with the phase index just before a phase's energy (and so
    // temperature) conditions are updated (coupled walls of other regions).
    void setBeforeEnergyBoundaries(std::function<void(int)> f) { beforeEnergyBoundaries_ = std::move(f); }
    // chtMultiRegionTwoPhaseEulerFoam's Courant number: 0.5 max over the
    // cells of max(sum |phi|, sum |phi1|, sum |phi2|)/V deltaT.
    scalar chtCourantNumber() const;
    // Per face of a patch: the phase's fraction, effective conductivity
    // Cp (alpha + alphat) and face-cell temperature (two-phase coupled walls).
    void wallPhaseData(int phase, label patch, Array<scalar>& alpha, Array<scalar>& kappaEff, Array<scalar>& Tc) const;
    // The same in OpenFOAM 13's forms (multiphaseCoupledTemperature): alpha,
    // kappaEff = kappa + Cp alphat (the thermo's stored kappa and Cp; a
    // laminar phase: kappa) and the face-cell T.
    void wallPhaseData13(int phase, label patch, Array<scalar>& alpha, Array<scalar>& kappaEff,
                         Array<scalar>& Tc) const;
    int phaseIndex(const std::string& name) const;
    thermo::FluidThermo& phaseThermo(int i) { return *phases_[static_cast<std::size_t>(i)].thermo; }
    // OpenFOAM 13 multiphaseEuler (of13()): the stages of one outer
    // corrector, as foamMultiRun calls them across regions: fvModels
    // correct, prePredictor, momentumPredictor, thermophysicalPredictor
    // (the region's nEnergyCorrectors), pressureCorrector and the transport
    // correctors.
    bool of13() const { return of13_; }
    void of13StageModels();
    void of13StagePre(bool finalIter);
    void of13StageMomentum(bool finalIter);
    void of13StageEnergy(bool finalIter);
    void of13StagePressure(bool finalIter);
    void of13StageTransport(bool finalIter);
    // Writes the fields of the current time (multi-region runs).
    void writeRegionFields() { writeFields(); }

    // One phase: fraction, velocity, fluxes and thermo, with the old-time
    // levels the equations use.
    // v1912 compressible::alphatPhaseChangeJayatillekeWallFunction and
    // alphatWallBoilingWallFunction (reactingEulerFoam): the convective
    // alphat of the Jayatilleke thermal wall law and, for a boiling liquid,
    // the RPI wall boiling model's evaporation rate dmdt and latent heat
    // flux mDotL per face (relaxed, so stateful).
    struct PhaseChangeWall {
        label patch = -1;
        bool boiling = false;
        scalar Prt = 0.85, Cmu = 0.09, kappa = 0.41, E = 9.8;
        // Wall boiling: the other phase, liquid (else vapour), the relaxation
        // factor as a function of time, the partitioning model (0
        // Lavieville, 1 phaseFraction, 2 linear, 3 cosine) and the liquid
        // models (LemmertChawla, TolubinskiKostanchuk, Cole).
        int other = -1;
        bool liquid = false;
        std::unique_ptr<fv::Function1<scalar>> relax;
        int partitioning = 0;
        scalar alphaCrit = 0.2, alphaLiquid1 = 0, alphaLiquid0 = 0;
        scalar Cn = 1, dRef = 6e-4, dMax = 0.0014, dMin = 1e-6;
        // Departure diameter: TolubinskiKostanchuk, or KocamustafaogullariIshii
        // (its contact angle phi and the pair's surface tension).
        bool departureKI = false;
        scalar kiPhi = 0, kiSigma = 0;
        // The transition and film boiling regimes, on when all six models
        // are given (Spiegler Leidenfrost temperature, Zuber critical heat
        // flux, HuaXu sub-cooling factor, Jeschar minimum heat flux,
        // Schroeder departure from nucleate boiling temperature, Bromley
        // film boiling), and the transition weight wp.
        bool film = false;
        scalar Tcrit = 374, chfCn = 0.131, Kburn = 1.5, Kmhf = 1, kg = 1.666, filmCn = 0.62, emissivity = 1, filmL = 0,
               wp = 1;
        Array<scalar> dmdt, mDotL, alphatConv, dDep, qq, AbyV;
    };
    struct Phase {
        std::string name;
        scalar residualAlpha = 0, alphaMax = 1;
        // OpenFOAM 13 fvModels phaseTurbulenceStabilisation: alphaInversion
        // (negative: none).
        scalar of13AlphaInversion = -1;
        // reactingEulerFoam: pressureWorkAlphaLimit of the phase's thermo
        // (the pressure work fades out below it; 0: off).
        scalar pressureWorkAlphaLimit = 0;
        // Diameter: constant d, isothermal d0 (p0/p)^(1/3), or IATE (the
        // interfacial area concentration kappai transported, d = 6/kappai
        // limited to [dMin, dMax]).
        bool isothermal = false, iate = false, velocityGroup = false;
        // OpenFOAM Foundation `diameterModel none`: never dispersed (its d
        // is a placeholder no model reads).
        bool noDiameter = false;
        // reactingEulerFoam: the isothermal diameter as fluid.correct() left
        // it (the pressure at the start of the outer corrector).
        std::unique_ptr<fv::volScalarField> dStored;
        scalar d = 0, d0 = 0, p0 = 0;
        // linearTsub: d linear in the liquid's subcooling Tsub = T_liquid -
        // Tsat(p) between (Tsub1, d1) and (Tsub2, d2), clipped to [d1, d2];
        // d1 without a saturation model.
        bool linearTsub = false;
        // OpenFOAM 13 residualDiameter: d (above), dResidual where alpha <
        // residualAlpha.
        bool residualDiameter = false;
        scalar dResidual = 0;
        std::string tsubLiquid;
        scalar tsubD1 = 0, tsubD2 = 0, tsubT1 = 0, tsubT2 = 0;
        scalar dMax = 0, dMin = 0, iateResidualAlpha = 0;
        bool iateWake = false;
        scalar Cwe = 0;
        // reactingEulerFoam: the IATE sources in list order, {type, coeffs}
        // (1 wakeEntrainmentCoalescence Cwe, 2 randomCoalescence Crc C
        // alphaMax, 3 turbulentBreakUp Cti WeCr, 4 phaseChange, 5
        // wallBoiling), and the phaseChange source's pair.
        std::vector<std::array<scalar, 4>> iateSrc;
        std::string iatePairName;
        std::unique_ptr<fv::volScalarField> kappai, dIate;
        io::FieldData kappaiData;
        std::unique_ptr<fv::volScalarField> alpha;
        std::unique_ptr<fv::volVectorField> U;
        // The files' data (patch types for writing); alpha.<phase> may have
        // none (alpha2 = 1 - alpha1).
        io::FieldData alphaData, UData;
        // OpenFOAM 13 alphaContactAngle: per patch, the angles (radians)
        // against each other phase (contactAngleProperties).
        struct Of13Theta {
            std::string other;
            scalar theta0 = 0, uTheta = 0, thetaA = 0, thetaR = 0;
            bool dynamic = false;
        };
        std::vector<std::vector<Of13Theta>> of13Theta;
        bool alphaFromFile = false;
        std::unique_ptr<fv::surfaceScalarField> phi, alphaPhi, alphaRhoPhi;
        // 1 on the boundary faces where phi is a fixed value (U fixed,
        // slip or partialSlip), whose values assignments leave unchanged.
        Array<scalar> phiFixed;
        std::unique_ptr<thermo::FluidThermo> thermo;
        // Kinetic energy |U|^2/2.
        std::unique_ptr<fv::volScalarField> K;
        // Continuity error ddt(alpha, rho) + div(alphaRhoPhi) per cell, and
        // the substantive derivative of U (virtual mass).
        Array<scalar> contErr;
        // -(fvOptions(alpha, rho) & rho): the option mass sources of the
        // phase (empty when no option applies to thermo:rho.<phase>).
        Array<scalar> contErrSrc;
        // ddt(alpha, rho) + div(alphaRhoPhi) alone, kept when contErrSrc is
        // set (the pressure equation's compressibility part uses the flow
        // part only).
        Array<scalar> contErrFlow;
        // reactingMultiphaseEulerFoam: the dilatation rate divU from the
        // last pressure equation (none before the first).
        Array<scalar> divU;
        Array<Vec3> DDtU;
        // Old-time levels (cells, and boundary faces where needed).
        Array<scalar> alpha0, alpha0B, rho0, rho0B, K0, phi0;
        // OpenFOAM 13: the old level's patch values are taken at the first
        // phase-fraction solution (OpenFOAM creates the old level there).
        bool alpha0Lazy = false;
        // OpenFOAM 13 with MRF zones: Sf . Uf (MovingPhaseModel::correctUf), and at the step start.
        Array<scalar> of13PhiUf, of13PhiUf0;
        // OpenFOAM 13 on a moving mesh: the face velocity Uf.<phase> (its
        // own field, mapped across the re-stitched couples) and at the
        // step start.
        Array<Vec3> of13Uf, of13Uf0;
        // Boundary faces where U is movingWallVelocity or
        // movingWallSlipVelocity (phaseSystem::correctBoundaryFlux leaves
        // them), and the patch types it was built for.
        Array<scalar> of13MovingWall;
        std::vector<int> of13MovingWallSig;
        // OpenFOAM 13: patches whose phase-flux patch field is the fixedValue
        // made from a non-assignable U.
        std::vector<label> of13PhiFixedPatches;
        Array<Vec3> U0B;
        bool hasAlpha0 = false;
        // Crank-Nicolson: the old-old levels (cells), each created as a copy
        // of the old level where OpenFOAM first asks for it, then shifted at
        // every time step.
        OldOld<scalar> alpha00, rho00, K00, he00;
        std::vector<OldOld<scalar>> Y00;  ///< CN: per specie (multi-component phases)
        OldOld<Vec3> U00;
        // Momentum transport (constant/turbulenceProperties.<phase>; null
        // for laminar Stokes, formed in the momentum equation), with what it
        // reads from the solver: alpha rho and nu = mu/rho, on cells and
        // boundary faces. The model is declared last so it goes first.
        std::unique_ptr<io::TurbulenceProperties> turbProps;
        std::unique_ptr<models::TransportServices> turbServices;
        std::unique_ptr<fv::volScalarField> alphaRho, nu;
        std::unique_ptr<models::IncompressibleMomentumTransport> turbulence;
        // reactingEulerFoam phases: EddyDiffusivity alphat = rho nut/Prt
        // (alphat.<phase>; alphatWallFunction faces with their own Prt).
        io::FieldData alphatData;
        std::unique_ptr<fv::volScalarField> alphat;
        // twoPhaseEulerFoam: the energy equation takes mut, but the
        // EddyDiffusivity still updates and writes alphat.<phase>.
        bool alphatWriteOnly = false;
        scalar Prt = 1;
        // multiComponentPhaseModel: the turbulent Schmidt number and the
        // inert specie (-1: none; the mass fractions are then normalised).
        bool multiComponent = false;
        // pureIsothermalPhaseModel, multiComponentIsothermalPhaseModel: no
        // energy equation; the thermo keeps T (IsothermalPhaseModel).
        bool isothermalPhase = false;
        // StationaryPhaseModel (reactingMultiphaseEulerFoam): no momentum,
        // its velocity and fluxes zero, its fraction fixed.
        bool stationary = false;
        // OpenFOAM 13 pureStationaryPhaseModel: a solid (heSolidThermo) phase
        // with an energy equation (SolidThermalPhaseModel).
        bool solidThermal = false;
        scalar Sct = 1;
        label inert = -1;
        // OpenFOAM 14 FickianEddyDiffusivity (turbProps->fickian): the binary
        // coefficient of each specie pair (i <= j, row-major: kind 0 a
        // constant, 1 FullerDiffusionCoefficient with its alpha and beta),
        // the mixture-averaged Dm of each specie on cells and boundary faces
        // (of14FickianDm, at the transport predictor and at first use) and
        // Prt/Sct.
        struct FickianD {
            int kind = 0;
            scalar value = 0, alpha = 0, beta = 0;
        };
        std::vector<FickianD> fickD;
        std::vector<std::unique_ptr<fv::volScalarField>> fickDm;
        bool fickDmValid = false;
        scalar fickPrtBySct = 0;
        // reactingPhaseModel: the phase's combustion model (laminar or PaSR,
        // from combustionProperties.<phase>), its chemistry, PaSR's kappa
        // (written as PaSR<rhoReactionThermo>:kappa.<phase>) and the heat
        // release kappa Qdot of the last correctThermo. reactionDone: a
        // correctThermo has run (the rates start at zero).
        bool reactingPhase = false, reactionDone = false;
        // OpenFOAM 13 laminar::correct: the time index of the last chemistry
        // integration.
        long long of13ChemTimeIndex = -1;
        // OpenFOAM 13: Qdot.<phase>, registered for the Qdot function object.
        std::unique_ptr<fv::volScalarField> QdotField;
        // OpenFOAM 13: continuityError.<phase> of a moving phase, for
        // function objects (the last correctContinuityError()).
        std::unique_ptr<fv::volScalarField> contErrField;
        thermo::ChemistrySettings chem;
        std::unique_ptr<thermo::Chemistry> chemistry;
        // phaseSurfaceArrhenius: per surface phase of the mechanism the
        // phase index and its area per unit volume (set before each solve).
        std::vector<int> chemSurfPhase;
        std::vector<Array<scalar>> chemSurfAv;
        std::unique_ptr<fv::volScalarField> combustionKappa;
        Array<scalar> Qdot;
        Array<scalar> alphatWallPrt;
        // alphat patches of the phase-change wall functions
        // (alphatPhaseChangeJayatilleke and alphatWallBoiling), updated with
        // alphat; their faces carry a negative alphatWallPrt.
        std::vector<std::unique_ptr<PhaseChangeWall>> pcWalls;
        // OpenFOAM 13: Cp and kappa on the boundary faces as of the last
        // thermo correct (the thermo's stored Cp_ and kappa_), kept when a
        // wall condition or wall boiling needs them; empty otherwise.
        Array<scalar> of13CpB, of13KappaB;
        // OpenFOAM 13 multiphaseExternalTemperature walls of T.<phase>.
        struct Of13ExternalWall {
            label patch = -1;
            std::unique_ptr<fv::Function1<scalar>> Q, q, h, Ta;
            scalar area = 0, emissivity = 0, layerRes = 0, relaxation = 1;
            bool haveEmissivity = false, haveLayers = false;
        };
        std::vector<Of13ExternalWall> of13ExternalWalls;
        // The nut wall function coefficients of each patch (nutkWallFunction
        // and the others; Cmu, kappa, E), for wall boiling.
        std::vector<std::array<scalar, 3>> of13NutWall;
        // OpenFOAM 13 compressible::alphatJayatillekeWallFunction patches (patch, Prt).
        std::vector<std::pair<label, scalar>> of13JayWalls;
    };
    const Phase& phase(int i) const { return phases_[static_cast<std::size_t>(i)]; }
    // reactingTwoPhaseEulerFoam's algorithm (phaseProperties names a phase
    // system type): the drag and virtual mass enter the momentum matrices
    // before relaxation, the blending weights the models by the continuous
    // fractions, the pressure equation recomputes the drag after the energy
    // equations, and the kinetic energy has no old-time level.
    bool reacting() const { return reacting_; }
    // reactingMultiphaseEulerFoam's algorithm (basicMultiphaseSystem of two
    // phases): both phase fractions transported (MULES limitSum), explicit
    // drag fluxes in the pressure equation, phase velocities corrected one
    // by one.
    bool multiphaseSystem() const { return multiphaseSystem_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // The phases' properties on cells and boundary faces.
    // Lift (0 constantCoefficient, 1 Tomiyama; reacting cases also 2
    // LegendreMagnaudet (c2 residualRe), 3 Moraga, 4 wallDamped around the
    // lift model `inner` with wall damping `damping` (0 none, 1 linear, 2
    // cosine, 3 sine; c4 Cd)), wall lubrication (0 Antal, 1 Frank, 2
    // TomiyamaWallLubrication) and turbulent dispersion (0
    // constantCoefficient, 1 LopezDeBertodano, 2 Burns, 3 Gosman) per
    // ordered pair.
    struct ForceModel {
        bool present = false;
        int type = 0;
        scalar c1 = 0, c2 = 0, c3 = 0, c4 = 0;
        int inner = 0, damping = 0;
        // OpenFOAM 13 wall damping: zeroWallDist (the damping's distance
        // starts there) and zeroInNearWallCells.
        scalar zeroWallDist = 0;
        bool zeroNearWall = false;
    };
    void phaseDiameter(int i, fv::volScalarField& d) const;
    void phaseNu(int i, fv::volScalarField& nu) const;
    void phaseCp(int i, fv::volScalarField& cp, bool cpv) const;
    void phaseKappa(int i, fv::volScalarField& kappa) const;
    // Blending functions f1, f2 of a model (linear between the fully and
    // partly dispersed fractions).
    void blending(int model, fv::volScalarField& f1, fv::volScalarField& f2) const;
    // A drag model of an ordered pair: 0 SchillerNaumann, 1 Ergun, 2 WenYu,
    // 3 GidaspowErgunWenYu, 4 GidaspowSchillerNaumann, 5 Gibilaro,
    // 6 IshiiZuber, 7 Lain, 8 SyamlalOBrien, 9 TomiyamaAnalytic,
    // 10 TomiyamaCorrelated, 11 TomiyamaKataokaZunSakaguchi, 12 Beetstra,
    // 13 Tenneti; with the Tomiyama swarm correction when swarm is set.
    struct DragModel {
        bool present = false;
        int type = 0;
        scalar residualRe = 0, residualEo = 0, residualE = 0, A = 0;
        bool swarm = false;
        scalar swarmResidualAlpha = 0, swarmL = 0;
        // AttouFerschneider (N-phase): the gas, liquid and solid phases and
        // E1, E2; K is given directly (no CdRe, no swarm correction).
        int afGas = -1, afLiquid = -1, afSolid = -1;
        scalar E1 = 0, E2 = 0;
        // OpenFOAM 14 corrected the gas-liquid viscous term's coefficient
        // from E2 (v1912, OpenFOAM 13) to E1.
        bool afGasLiquidE1 = false;
        // OpenFOAM 13 aerosolDrag (type 15): the gas mean free path from
        // sigma, and the Cunningham coefficients A1-A3.
        scalar aeroSigma = 0, A1 = scalar(2.514), A2 = scalar(0.8), A3 = scalar(0.55);
        // OpenFOAM 13 timeScaleFiltered (> 0: minRelaxTime): CdRe limited to
        // d^2 rho_d/(0.75 Cs rho_c nu_c minRelaxTime).
        scalar minRelaxTime = 0;
    };
    // AttouFerschneider's K of the pair (a, b) (any order).
    void attouFerschneiderK(const DragModel& dm, int a, int b, fv::volScalarField& K) const;
    // An aspect ratio model of an ordered pair: -1 none, 0 constant (E0),
    // 1 VakhrushevEfremov, 2 Tomiyama (wall-corrected), 3 Wellek.
    struct AspectModel {
        int type = -1;
        scalar E0 = 0;
    };
    // Reads a drag model of an ordered pair (dispersed phase disp) and its
    // swarm correction; the type list depends on the solver.
    DragModel readDragModel(const std::string& src, const io::Dictionary& d, const std::string& pair, int disp) const;
    AspectModel readAspectModel(const std::string& src, const io::Dictionary& d, const std::string& pair) const;
    // The aspect ratio E of phase disp dispersed in phase cont.
    void aspectRatio(const AspectModel& a, int disp, int cont, scalar sigma, fv::volScalarField& E) const;
    bool needsWallDistance(const AspectModel& a) const { return a.type == 2; }
    // The virtual mass coefficient Cvm of phase disp in phase cont:
    // constant, or Lamb's from the aspect ratio E (cells and faces).
    void virtualMassCvm(bool lamb, scalar Cvm, int disp, int cont, const AspectModel& a, scalar sigma,
                        fv::volScalarField& out) const;
    // A heat transfer model's K of phase disp in phase cont (cells):
    // 0 RanzMarshall, 1 spherical, 2 constantNu.
    void heatTransferK(int type, scalar Nu, int disp, int cont, scalar residualAlpha, bool cpv, scalar* out,
                       scalar minRelaxTime = 0) const;

    // Drag K (cells and boundary faces), virtual mass and heat transfer
    // coefficients (cells).
    void dragCoefficient(fv::volScalarField& Kd) const;
    void dispersedDrag(int disp, fv::volScalarField& K) const;
    // The drag model's CdRe of the pair with phase disp dispersed.
    void dispersedCdRe(int disp, fv::volScalarField& CdRe) const;
    void dragOrCdRe(int disp, fv::volScalarField& out, bool cdReOnly) const;
    // The same for phase disp dispersed in phase cont with the given drag
    // model (and the pair's aspect ratio model and surface tension).
    // mode 0: K = max(alpha_d, residualAlpha_d) Ki, 1: CdRe, 2: Ki.
    void dragOrCdRe(int disp, int cont, const DragModel& m, const AspectModel& a, scalar sigma, fv::volScalarField& out,
                    int mode) const;
    // Lift plus wall lubrication (blended, zero on the faces where phase
    // 1's flux is fixed), the force on phase 1 (twoPhaseSystem::F).
    void interfacialForce(fv::volVectorField& F);
    // One of them (model 3 lift, 4 wall lubrication) into x; false if no
    // pair has the model.
    bool blendedForce(int model, fv::volVectorField& x);
    // The lift and wall-lubrication parts of interfacialForce (forces on
    // phase 0, zero on phase 0's fixed-flux faces); any*: a model exists.
    void liftAndWallLubrication(fv::volVectorField& L, fv::volVectorField& W, bool& anyL, bool& anyW);
    // The unblended force of one model on phase disp dispersed in phase
    // cont: alpha_d Fi (lift, model 3) or the wall lubrication (model 4),
    // wall-damped where the lift model asks for it, with the wall values
    // of Fi taken from the wall cells in reacting cases (zeroGradWalls).
    // fiOnly: Fi, without the alpha_d factor and the wall damping.
    void pairForce(int model, const ForceModel& m, int disp, int cont, const AspectModel& a, scalar sigma,
                   fv::volVectorField& F, bool fiOnly = false);
    // faceMomentum: the blended face force Ff of lift (3) or wall
    // lubrication (4) on the stored pair's first phase, interpolate(alpha_d)
    // flux(Fi) per model; false if neither direction has a model.
    bool blendedFaceForce(int model, fv::surfaceScalarField& Ff);
    // The lift coefficient of lift model type t (not wallDamped).
    void liftCoefficient(const ForceModel& m, int t, int disp, int cont, const AspectModel& a, scalar sigma,
                         fv::volScalarField& Cl);
    void ensureWallDistance();
    void readLiftModel(const std::string& src, const io::Dictionary& d, ForceModel& m, int t, bool hasAspectRatio,
                       const std::string& pair);
    // Wall-patch boundary values set to the wall cells' (zeroGradWalls).
    void zeroGradWallValues(fv::volVectorField& x);
    void eotvos(int disp, int cont, scalar sigma, const fv::volScalarField& dd, fv::volScalarField& Eo) const;
    // Turbulent dispersion diffusivity D (twoPhaseSystem::D).
    // only: -1 every model, 0 the (phase 0 in phase 1) model alone, 1 the
    // (phase 1 in phase 0) model alone (each with its blending weight).
    void turbulentDispersion(fv::volScalarField& D, int only = -1) const;
    bool hasInterfacialForce() const;
    bool hasTurbulentDispersion() const;
    // Eo = |rho_d - rho_c| |g| d^2/sigma of the pair with phase disp
    // dispersed, for the diameter dd (cells and boundary faces).
    void eotvos(int disp, const fv::volScalarField& dd, fv::volScalarField& Eo) const;
    void segregatedDrag(fv::volScalarField& K) const;
    void segregatedDrag(int ia, int ib, scalar m, scalar n, fv::volScalarField& K) const;
    void virtualMassCoefficient(Array<scalar>& Vm) const;
    void heatTransferCoefficient(Array<scalar>& Kh) const;
    // calcPhi: alphaf1 phi1 + alphaf2 phi2.
    void mixtureFlux();
    // U = alpha1 U1 + alpha2 U2 and rho = alpha1 rho1 + alpha2 rho2.
    void mixtureVelocity();
    void mixtureDensity();
    // The moving phases' fraction sum as phaseSystem::rho()/U() form it.
    void movingAlphaSum(Array<scalar>& cells, Array<scalar>& faces) const;
    // twoPhaseSystem::solve.
    void solveAlpha(bool finalIter = false);
    // multiphaseSystem::solve (reactingMultiphaseEulerFoam).
    void solveAlphasMultiphase();
    // rDtc: the per-cell 1/deltaT of local time stepping (null otherwise).
    void solveAlphasMultiphaseOnce(scalar dt, const std::vector<Array<scalar>>& psi0, const scalar* rDtc = nullptr);
    int nPhases() const { return static_cast<int>(phases_.size()); }

    // reactingMultiphaseEulerFoam (basicMultiphaseSystem of any number of
    // phases): the interfacial models of each unordered pair (a, b), a < b
    // in the phases' order; index 0 of the ordered models is "a in b".
    struct MPair {
        int a = 0, b = 0;
        bool drag[2] = {false, false};
        DragModel dragM[2];
        bool segregated = false;
        scalar segM = 0, segN = 0;
        // OpenFOAM 13 general drag models of the interface displaced by a
        // third phase (a_b_displacedBy_c): {c, model}.
        std::vector<std::pair<int, DragModel>> dispDrag;
        bool vm[2] = {false, false};
        scalar Cvm[2] = {0, 0};
        bool vmLamb[2] = {false, false};
        bool ht[2] = {false, false};
        // heat transfer model: 0 RanzMarshall, 1 spherical, 2 constantNu (Nu)
        int htType[2] = {0, 0};
        scalar htNu[2] = {0, 0};
        scalar htResidualAlpha[2] = {0, 0};
        // OpenFOAM 13 timeScaleFiltered (> 0: minRelaxTime): K limited to
        // max(alpha_d, ra) Cp_d rho_d/minRelaxTime.
        scalar htMinRelax[2] = {0, 0};
        // OpenFOAM 13 two-resistance heat transfer (a_dispersedIn_b_inThe_c):
        // htSide[s][k], s the side (0 phase a, 1 phase b), k the dispersed
        // phase (0 a in b, 1 b in a); the same model types as ht (3:
        // OpenFOAM 13's spherical, with the dispersed phase's conductivity).
        struct SideHt {
            bool present = false;
            int type = 0;
            scalar Nu = 0, residualAlpha = 0;
        };
        SideHt htSide[2][2];
        bool htSided = false;
        scalar sigma = 0;
        // interfaceCompression entry (cAlpha): the surface tension enters
        // the pressure equation only for pairs that have one.
        bool hasCAlpha = false;
        scalar cAlpha = 0;
        // Lift and wall lubrication of (a in b) [0] and (b in a) [1], and
        // their aspect ratio models.
        ForceModel lift[2], wallLub[2];
        AspectModel aspect[2];
        // v1912 pair orientation of the lift [0] and wall lubrication [1]
        // fluxes: +1, or -1 where its stored pair and blended model name
        // the phases in opposite orders; and the phase whose fixed fluxes
        // zero the force (the blended model's phase1).
        scalar forceSign[2] = {1, 1};
        int fixedPhase[2] = {0, 0};
        // Turbulent dispersion of (a in b) [0] and (b in a) [1]: its flux
        // uses the stored pair's first phase fraction (tdStored), and is
        // zero where the blended model's first phase (tdFixed) has a fixed
        // flux.
        ForceModel td[2];
        int tdStored = 0, tdFixed = 0;
    };
    // Blending of a model (0 drag, 1 virtual mass, 2 heat transfer): none
    // (the continuous phase) or linear (per-phase continuous limits).
    struct MBlending {
        bool none = false;
        int continuous = -1;
        std::vector<scalar> full, part;
        // linear: per phase, whether it can be continuous (OpenFOAM 13's
        // "none" limits make it never continuous); empty: every phase.
        std::vector<char> canCont;
        bool canBeContinuous(int i) const { return canCont.empty() || canCont[static_cast<std::size_t>(i)] != 0; }
        // hyperbolic: f = (1 + tanh((4/transitionAlphaScale)(alpha -
        // minContinuousAlpha)))/2 (minContinuousAlpha kept in full).
        bool hyperbolic = false;
        scalar scale = 0;
    };
    const std::vector<MPair>& multiphasePairs() const { return mpairs_; }
    void readMultiphaseModels(const io::Dictionary& pp);
    void foundationMultiphaseEulerNotices(const std::string& why);
    void markIsothermalEnergySolversUsed();
    // f1 weights "a in b" (b continuous), f2 "b in a".
    void pairBlending(int model, const MPair& pr, fv::volScalarField& f1, fv::volScalarField& f2) const;
    // phiF_i = sum over the pairs' blended lift and wall-lubrication forces
    // F (on a, -F on b) of +-flux(rAU_i F); null for phases without one.
    void multiphaseForceFluxes(const std::vector<std::unique_ptr<fv::volScalarField>>& rAU,
                               std::vector<std::unique_ptr<fv::surfaceScalarField>>& phiF);
    // D of a pair's blended turbulent dispersion (cells and boundary
    // faces; zero on the boundary faces where tdFixed's flux is fixed);
    // only = 0 or 1 keeps just (a in b) or (b in a).
    void pairTurbulentDispersion(const MPair& pr, fv::volScalarField& D, int only = -1) const;
    // The blended lift (model 3) or wall-lubrication (4) force a pair
    // applies to its phase a (phase b receives minus it); false without one.
    bool pairBlendedForce(int model, const MPair& pr, fv::volVectorField& x);
    // out (+ or -)= flux(rAU F), created on first use.
    void addForceFlux(const fv::volScalarField& rAU, const fv::volVectorField& F, bool minus,
                      std::unique_ptr<fv::surfaceScalarField>& out);
    // The blended drag K of a pair (cells and boundary faces; zero on the
    // boundary faces where phase a's flux is fixed).
    void pairDrag(const MPair& pr, fv::volScalarField& K) const;
    // Blended virtual mass and heat transfer coefficients (cells).
    void pairVirtualMass(const MPair& pr, Array<scalar>& Vm) const;
    void pairHeatTransfer(const MPair& pr, Array<scalar>& Kh) const;
    // The momentum transfer of each phase from all pairs: drag sum K, the
    // virtual mass sum Vm and sum Vm DDtU_other (cells).
    struct PhaseTransfer {
        std::unique_ptr<fv::volScalarField> Kd;
        Array<scalar> Vm;
        Array<Vec3> VmDDtUOther, VmMrfOther;
        // Pairs: the drag K of each, with the other phase.
        std::vector<std::pair<const fv::volScalarField*, int>> drags;
    };
    void multiphaseTransfer(std::vector<PhaseTransfer>& pt, std::vector<std::unique_ptr<fv::volScalarField>>& pairK);
    // Surface tension flux of phase i (multiphaseSystem::surfaceTension):
    // sum over pairs with interfaceCompression entries.
    // False (and out untouched) when no pair of phase i has one.
    bool surfaceTensionFlux(int i, Array<scalar>& out) const;
    // K = -div(nHatfv & Sf) of the pair's interface (no contact angles).
    void pairCurvature(int i, int j, fv::volScalarField& K) const;
    void pairNHatf(int i, int j, fv::surfaceScalarField& nf) const;
    // OpenFOAM 13 correctContactAngle on the boundary faces of nHatfv . Sf.
    void of13ContactAngle(int i, int j, fv::surfaceScalarField& nf) const;
    void of13ReadContactAngles();
    // Adds interface compression of pair (i, j) to mphir (= -phir).
    void interfaceCompression(int i, int j, scalar cAlpha, fv::surfaceScalarField& mphir) const;
    // OpenFOAM 13 phaseSystem::solve compression flux of phase i against j.
    void of13Compression(int i, int j, fv::surfaceScalarField& alphaPhi) const;
    void correctPressureMultiphaseN(const std::vector<PhaseTransfer>& pt, bool finalIter);
    // PIMPLE partialElimination (MomentumTransferPhaseSystem): the
    // velocities and fluxes (pU) or fluxes (pUf) from the implicit drag
    // system after the pressure corrector.
    void partialEliminationCells(const std::vector<PhaseTransfer>& pt,
                                 const std::vector<std::unique_ptr<fv::volScalarField>>& rAU);
    void partialEliminationFaces(const std::vector<std::unique_ptr<fv::surfaceScalarField>>& rAUf);
    // reactingMultiphaseEulerFoam with faceMomentum yes
    // (reacting_multiphase_face.cpp): pUf/UEqns.H, the pairs' face drag,
    // virtual mass and force fluxes, and pUf/pEqn.H's predicted fluxes.
    void stepMultiphaseFace(bool finalIter, const io::Dictionary* pimple);
    void pairFaceDrag(const MPair& pr, fv::surfaceScalarField& Kf) const;
    void pairFaceVirtualMass(const MPair& pr, fv::surfaceScalarField& Vmf) const;
    bool pairFaceForce(int model, const MPair& pr, fv::surfaceScalarField& Ff);
    void multiphaseFaceCoefficients(std::vector<std::unique_ptr<fv::surfaceScalarField>>& rAUf,
                                    std::vector<std::unique_ptr<fv::surfaceScalarField>>& alphaRho0f);
    void multiphaseFaceForceFluxes(const std::vector<std::unique_ptr<fv::surfaceScalarField>>& rAUf,
                                   std::vector<std::unique_ptr<fv::surfaceScalarField>>& phiFf);
    // One outer corrector of reactingMultiphaseEulerFoam.
    void stepMultiphase(bool finalIter, const io::Dictionary* pimple);
    // OpenFOAM 13 multiphaseEuler (two_phase_euler_of13.cpp): one outer
    // corrector of the module's own algorithm (phaseSystem::solve, the
    // momentum equations without the interfacial terms, the energy
    // equations, cellPressureCorrector with the implicit drag and virtual
    // mass coupling), selected for Foundation cases whose models it covers.
    bool of13Supported(std::string& why) const;
    // wallHeatFlux of one phase (the function object's "phase"): coef =
    // alpha kappa on the boundary faces and the phase's T, for a stationary
    // solid phase (isotropic conduction); false for an unknown phase.
    bool of13PhaseWallHeatFlux(const std::string& name, Array<scalar>& coef, const fv::volScalarField*& field) const;
    bool of13TurbulenceSupported(const Phase& ph) const;
    void of13ReadTurbulenceStabilisation();
    // OpenFOAM 13 momentumTransferSystem::Fs: adds the flux of the blended
    // lift and wall-lubrication forces and the turbulent dispersion
    // (Df snGrad(alpha_k/max(alpha_a + alpha_b, residualAlpha_k)) magSf) of
    // every pair to the phases' explicit force fluxes Fg (faces).
    void of13ForceFluxes(std::vector<Array<scalar>>& Fg);
    // faceMomentum: the blended lift (3) or wall lubrication (4) face force
    // flux of a pair (on its first phase).
    void of13FaceForce(int model, const MPair& pr, Array<scalar>& Ff);
    // The blended turbulent dispersion D of a pair (OpenFOAM 13 models;
    // zero on the boundary faces where either phase's flux is fixed).
    void of13TurbulentDispersion(const MPair& pr, fv::volScalarField& D);
    void of13PairForce(int model, const MPair& pr, fv::volVectorField& F, std::vector<Vec3>* procF = nullptr,
                       bool* pinF = nullptr);
    // OpenFOAM 13/14 phaseForces: each force summed over the phase's pairs.
    void of13PhaseForceFields(int p, std::vector<io::FieldData>& out);
    void of13TurbulenceStabilisation(int i, fv::fvScalarMatrix& eqn) const;
    void stepOf13(bool finalIter, const io::Dictionary* pimple);
    const io::Dictionary* of13Pimple() const;
    // The region's Courant numbers (OpenFOAM 13 correctCoNum; printed).
    void of13RegionCourant(scalar& mean, scalar& co) const { courant(mean, co); }
    void of13SolveAlphas(bool finalIter);
    // OpenFOAM 13 multiphaseEuler on a moving mesh (two_phase_euler_of13_motion.cpp):
    // moveMesh and motionCorrector of the first outer corrector (divU0, the
    // move, the phases' moving walls, phaseSystem::correctPhi), the face
    // velocities (createUf, correctUf) and the mesh flux terms.
    bool of13MovingSupported(std::string& why) const;
    void of13InitUf();
    void of13InitMrfUf();
    void of13MoveMesh(bool finalIter);
    void of13CorrectPhi(const Array<scalar>& divU0, bool finalIter);
    void of13CorrectUf(int i);
    // phi + meshPhi (fvc::absolute; phi itself on a static mesh).
    fv::surfaceScalarField of13Absolute(const fv::surfaceScalarField& phi) const;
    const Array<scalar>& of13MovingWallMask(Phase& ph) const;
    void remapSolverStitchedFaceFields(const NonConformalStitchLayout& before,
                                       const NonConformalStitchLayout& after) override;
    // sum_i interpolate(max(alpha_i, 0)) interpolate(rA_i) pPrimef_i.
    void of13AlphaDByAf(fv::surfaceScalarField& out);
    void of13ReferenceAlpha(const std::vector<int>& solve);
    void of13Momentum(bool finalIter);
    void of13Energy(bool finalIter);
    void of13Pressure(bool finalIter, const io::Dictionary* pimple);
    void of13ReadControls();
    // OpenFOAM 13 blending (blendingMethod::f1DispersedIn2/f2DispersedIn1 of
    // the model's method, linear or none): cells and boundary faces.
    void of13Blending(int model, const MPair& pr, fv::volScalarField* f1D2, fv::volScalarField* f2D1) const;
    // The blended interface coefficients (cells and boundary faces).
    void of13Drag(const MPair& pr, fv::volScalarField& K) const;
    // OpenFOAM 13 blendingMethod::fDisplaced of a pair: 1 - f({a, b}, {}).
    void of13BlendingDisplaced(int model, const MPair& pr, fv::volScalarField& fD) const;
    // faceMomentum: Kf of the dispersed drag models (constant blending).
    void of13FaceDrag(const MPair& pr, fv::surfaceScalarField& Kf) const;
    void of13SegregatedDrag(const MPair& pr, fv::volScalarField& K) const;
    void of13VirtualMass(const MPair& pr, fv::volScalarField& K) const;
    void of13HeatTransfer(const MPair& pr, Array<scalar>& H) const;
    // OpenFOAM 13 two-resistance heat transfer: the blended K of side
    // phase `phase` of a sided pair (residualAlpha < 0: the models' own).
    void of13SideHeatTransfer(const MPair& pr, int phase, scalar residualAlpha, Array<scalar>& K) const;
    // OpenFOAM 13 phase change fvModels (heatTransferLimitedPhaseChange):
    // read, mDot updated at the start of each outer corrector and before
    // each pressure equation, and their sources: the mass of phase i (+=
    // into m, false without any), the momentum (massTransfer: the other
    // phase's velocity for mass gained, an implicit sink for mass lost) and
    // the energy (phaseChange: hs(p, Tchange), the latent heat by
    // Lfraction, optionally semi-implicit).
    // OpenFOAM 13 wallBoiling (RPI): the model's settings and, per boiling
    // patch (alphatBoilingWallFunction on alphat of both phases), the
    // wallBoilingPhaseChangeRate state: wet fraction, departure diameter and
    // frequency, nucleation site density, quenching and evaporative heat
    // fluxes, the liquid's and vapour's alphat and the face rate mDot.
    struct Of13WallBoiling {
        int partition = 0;  // 0 Lavieville, 1 phaseFraction, 2 linear, 3 cosine
        scalar alphaCrit = 0.2, alphaLiquid0 = 0, alphaLiquid1 = 1;
        scalar Cn = 1, NRef = scalar(9.922e5), deltaTRef = 10;
        scalar dRef = scalar(6e-4), dMax = scalar(0.0014), dMin = scalar(1e-6);
        scalar Cf = scalar(1.18);
        scalar tolerance = 0, Prt = scalar(0.85), waitingTimeRatio = scalar(0.8);
        bool liquidTWallFunction = true;
        struct WallPatch {
            label patch = -1, start = 0, boundaryStart = 0, size = 0;
            // The face cells and, per distinct face cell, its faces in patch
            // order (CSR), for the cells' sum of the face rates.
            Array<label> cells, sumCells, sumOffsets, sumFaces;
            label nSumCells = 0;
            Array<scalar> wet, dDep, fDep, N, qQ, qE, atL, atV, mDot;
        };
        std::vector<WallPatch> patches;
        // phaseSurfaceBoiling (kind 5): boiling on the surface of the
        // (stationary) phase `solid`, per cell: the liquid-solid pair (its
        // two-resistance heat transfer), the model's state and OpenFOAM
        // 14's latent heat (both enthalpies at Tsat).
        int solid = -1, lsPair = -1;
        bool latentAtTsat = false;
        Array<scalar> cWet, cDep, cFDep, cN, cQq, cQe;
        // wallCondensation (kind 6): the condensing specie of the vapour
        // (p1), Prt (above) and Sct, and per patch face (WallPatch) wet = condensing, atL and
        // atV the phases' wall alphat, mDot the rate; specieSemiImplicit's
        // linearisation (mDotDy, written only).
        label specie = -1;
        scalar Sct = scalar(0.7);
        Array<scalar> mDotDy;
    };
    struct Of13PhaseChange {
        std::string name;
        int p1 = 0, p2 = 0;  // the `phases` pair (mDot > 0: from p1 to p2)
        int mpair = -1;
        // phaseSurfaceCondensation (kind 7): the pair whose diffusive mass
        // transfer K the model uses (vapour, solid); -1: mpair.
        int dmPair = -1;
        bool semiImplicit = false;
        scalar relax = 1;
        int satType = 0;  // 0 constant (Tsat), 2 table (satX, satY)
        scalar Tsat = 0;
        Array<scalar> satX, satY;
        Array<scalar> mDot;
        // pressureImplicit: the rate's derivative with respect to pressure
        // (heatTransferLimitedPhaseChange), linearised into p_rgh's equation.
        bool pressureImplicit = false;
        Array<scalar> dmDotdp;
        // kind 2: wallBoiling; kind 3: reactionDrivenPhaseChange (species);
        // kind 5: phaseSurfaceBoiling.
        std::unique_ptr<Of13WallBoiling> wb;
        // massDiffusionLimitedPhaseChange (kind 1): the interface
        // temperature Ts, nIter, the model's species, and per side (0: p1,
        // 1: p2) its interface composition entries (saturated: one specie
        // and its vapour pressure; Henry: k per specie, with the specie's
        // index in the other phase), the diffusive mass transfer models of
        // that side (a in b, b in a: type 0 none, 1 spherical, 2 Frossling,
        // with Le) under the model's blending, and the specie sources
        // Su + Sp Y.
        int kind = 0;
        label nIter = 1;
        Array<scalar> Ts;
        int pressureIndex = 0;
        MBlending blending;
        std::vector<std::string> species;
        // reactionDrivenPhaseChange: <name>:mDot_<specie> per specie when
        // controlDict's cacheTemporaryObjects keeps it (else null), as last
        // evaluated (the energy equation), for writeObjects.
        std::vector<std::unique_ptr<fv::volScalarField>> cachedMDot;
        // kind 4: multiphaseEuler::cavitation (Kunz), constant pSat.
        struct Cavitation {
            scalar pSat = 0, UInf = 0, tInf = 0, Cc = 0, Cv = 0;
        } cav;
        struct Entry {
            std::string name;
            label specie = -1;  // in this side's phase
            label other = -1;   // Henry: in the other phase
            int kind = 0;       // 0 saturated, 1 Henry
            scalar Le = 1, kH = 0;
            std::array<scalar, 8> sat{};  // SatModel: type A B C D E F p
            Array<scalar> Su, Sp;
        };
        struct Side {
            std::vector<Entry> entries;
            int dmt[2] = {0, 0};
            scalar dmtLe[2] = {1, 1};
        } side[2];
    };
    void of13ReadPhaseChange();
    void of13CorrectMDot(Of13PhaseChange& pc);
    void of13CorrectPhaseChange();
    void of13CorrectMassDiffusion(Of13PhaseChange& pc);
    void of13MassDiffusionMDot(Of13PhaseChange& pc) const;
    // name empty: all species.
    void of13MassDiffusionRate(const Of13PhaseChange& pc, Array<scalar>& out, const std::string& name = {}) const;
    void of13MassDiffusionK(const Of13PhaseChange& pc, int side, Array<scalar>& K) const;
    void of13PressurePhaseChange();
    void of13CavitationCoeffs(const Of13PhaseChange& pc, Array<scalar>& c, Array<scalar>& v) const;
    void of13CavitationMDot(const Of13PhaseChange& pc, Array<scalar>& out) const;
    void of13ReadMassDiffusion(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src);
    bool of13ReadPhaseChangeField(const std::string& name, Array<scalar>& out) const;
    void of13PhaseChangeSpecies(int i, label k, fv::fvScalarMatrix& M) const;
    // The index of the phase change specie in the thermo of side `side`
    // (0: p1, 1: p2), -1 for a pure phase or none.
    label of13PhaseChangeSpecie(const Of13PhaseChange& pc, int side, const std::string& name) const;
    // OpenFOAM 13 compositionPredictor: the species equations of the
    // multi-component phases, then normaliseY.
    void of13Composition(bool finalIter);
    // OpenFOAM 14 FickianEddyDiffusivity of multi-component phases
    // (two_phase_euler_of14_fickian.cpp): reads the binary coefficients,
    // updates Dm, the species' DEff = rho Dm + (Prt/Sct) alphat, and adds the
    // heat flux of the species' enthalpies to an energy equation.
    void of14ReadFickian(int i);
    void of14FickianDm(int i);
    void of14FickianDEff(int i, label k, fv::volScalarField& out);
    void of14FickianHeatFlux(int i, fv::fvScalarMatrix& M);
    void of13NormaliseY(int i);
    void of13CorrectReactions();
    bool of13PhaseChangeMass(int i, Array<scalar>& m) const;
    // reactionDrivenPhaseChange (kind 3): the rate of specie q of the model
    // (q < 0: the total) from the current alpha1 and reaction rates; the
    // rate a model gives now (kind 3 into scratch, otherwise the stored mDot).
    void of13ReactionMDot(const Of13PhaseChange& pc, int q, Array<scalar>& out) const;
    const scalar* of13PhaseChangeRate(const Of13PhaseChange& pc, Array<scalar>& scratch) const;
    void of13PhaseChangeMomentum(int i, fv::fvVectorMatrix& M) const;
    // massTransfer::addSup(alpha, rho, field) for a phase's turbulence
    // field (k, epsilon, omega): posPart(S) field_other + fvm::Sp(negPart(S), field).
    void of13PhaseChangeTurbulence(int i, fv::fvScalarMatrix& M) const;
    // The `sources { <phase change model> {...} }` entry of a turbulence
    // field whose other phase lacks the field (OpenFOAM 13 fvFieldSource):
    // type 0 uniformInletOutlet (inflow takes the value, outflow is
    // implicit), 1 uniformFixedValue (all flow takes the value), 2
    // internal (all flow implicit). Read on first use.
    struct Of13FieldSource {
        int type = 0;
        std::unique_ptr<fv::Function1<scalar>> value;
    };
    const Of13FieldSource& of13FieldSource(const std::string& field, const std::string& model) const;
    mutable std::vector<std::pair<std::string, Of13FieldSource>> of13FieldSources_;
    void of13PhaseChangeEnergy(int i, fv::fvScalarMatrix& M) const;
    void of13PhaseChangeH(const Of13PhaseChange& pc, scalar residualAlpha, Array<scalar>& H1, Array<scalar>& H2) const;
    // The saturation temperature of the model at n pressures (constant or
    // a linear table of p).
    void of13Tsat(const Of13PhaseChange& pc, const scalar* p, label n, scalar* out) const;
    void of13ReadSaturation(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src);
    // pressureImplicit: pEqnComp -= correction(fvm::Sp(s dmDotdp, p_rgh))/rho.
    void of13PressureImplicitPhaseChange(int i, Array<scalar>& D, Array<scalar>& S) const;
    // wallBoiling (two_phase_euler_of13_boiling.cpp).
    void of13ReadWallBoiling(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src);
    void of13CorrectWallBoiling(Of13PhaseChange& pc);
    void of13PublishContinuityErrors();
    void of13ReadSurfaceBoiling(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src);
    void of13CorrectSurfaceBoiling(Of13PhaseChange& pc);
    void of13SurfaceBoilingWrite(const Of13PhaseChange& pc, std::vector<io::FieldData>& data) const;
    void of13WallBoilingPatch(Of13PhaseChange& pc, Of13WallBoiling::WallPatch& w);
    // alphatBoilingWallFunction faces of phase i take the wall boiling's
    // alphat (liquid or vapour).
    void of13BoilingAlphat(int i);
    void of14ReadWallCondensation(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src);
    void of14CorrectWallCondensation(Of13PhaseChange& pc);
    void of14WallCondensationWrite(const Of13PhaseChange& pc, std::vector<io::FieldData>& data) const;
    void of14ReadSurfaceCondensation(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src);
    void of14CorrectSurfaceCondensation(Of13PhaseChange& pc);
    void of13WallBoilingWrite(const Of13PhaseChange& pc, std::vector<io::FieldData>& data) const;
    bool wallBoilingPropertyField(const std::string& property, io::FieldData& out) const override;
    bool phaseMapField(io::FieldData& out) const override;
    bool phaseYPlusPatch(const std::string& phase, label patchi, scalar* out) const override;
    // multiphaseExternalTemperature: read, and the mixed coefficients of
    // phase i's walls before its energy equation.
    void of13ReadExternalWalls();
    void of13ExternalWallCoeffs(int i);
    // Stored Cp and kappa of the boundary faces after a thermo correct.
    void of13StoreBoundaryCpKappa(int i);
    void of13JayatillekeAlphat(int i);
    void of13ReadNutWalls(int i);
    bool of13NeedsBoundaryCp_ = false;
    std::vector<Of13PhaseChange> of13Pc_;
    // The DUDt matrices' A and H of a phase (fvm::ddt(U) + fvm::div(phi, U)
    // - fvm::Sp(div(phi), U)), cells and boundary faces.
    // ddt false: UgradU only (faceMomentum virtual mass).
    void of13DUDt(int i, fv::volScalarField& A, fv::volVectorField& H, bool ddt = true) const;
    // IATE: the kappai equation and the diameter (fluid.correct()).
    void correctIATE(int i, bool finalIter);
    void correctIATEReacting(int i, bool finalIter);
    // OpenFOAM 13 IATE (multiphaseEuler).
    void correctIATEOf13(int i, bool finalIter);
    void iateDsm(int i, fv::volScalarField& d) const;
    void iateSource(int i, Array<scalar>& R) const;
    // reactingTwoPhaseEulerFoam's population balance (velocityGroup
    // diameter, reacting_population_balance.cpp): read, fields, and the
    // size-group equations after the phase fractions (fluid.solve()).
    void readPopulationBalance(const io::Dictionary& pp);
    void initPopulationBalance(int vg);
    void solvePopulationBalance(bool finalIter);
    void popBalSources();
    void popBalSauterDiameter(int vg);
    // OpenFOAM 13's populationBalanceModel (multiphaseEuler, one velocity
    // group; reacting_population_balance_of13.cpp): read, fields, the
    // size-group equations after the phase fractions, and the velocity
    // group's correct (scale, Sauter diameter).
    void readPopBal13(const io::Dictionary& pp);
    void initPopBal13();
    void solvePopBal13(bool finalIter);
    void correctPopBal13(bool finalIter);
    void popBal13Sources();
    void popBal13Diameter();
    void popBal13Shape(std::size_t b, std::size_t e, bool finalIter);
    void popBal13PhaseChangeSources();
    // OpenFOAM 13 phase.diameter().Av(): 6 alpha/d (constant diameter) or
    // alpha sum_i f_i a_i/x_i (velocity group).
    void of13PhaseAv(int phase, Array<scalar>& out) const;
    void popBal13CollisionDiameters(std::size_t only = static_cast<std::size_t>(-1));
    int popBal13Group(int phase) const;
    void popBal13Mixture();
    void addPopBal13Momentum(int i, fv::fvVectorMatrix& M) const;
    // The population balance's mass transfer into phase i (sum of its pairs'
    // pDmdt, + for the pair's first phase); false when it has none.
    bool popBalPhaseDmdt(int i, Array<scalar>& dmdt) const;
    // PhaseTransferPhaseSystem (phaseTransfer deposition models): read the
    // table, recompute rDmdt (fluid.correct()), and the mass transfer of
    // every source into phase i (dmdts(): phase transfer, then the
    // population balance, then thermal phase change); false when none.
    void readPhaseTransfer(const io::Dictionary& pp, const std::string& src);
    void correctPhaseTransfer();
    bool phaseMassTransferDmdt(int i, Array<scalar>& dmdt) const;
    // The interfacial mass-transfer pairs (phase 1, phase 2, dmdt into phase
    // 1) that the momentum and one-resistance energy equations see.
    std::vector<std::pair<std::pair<int, int>, const scalar*>> massTransferPairs() const;
    // OneResistanceHeatTransferPhaseSystem's mass transfer terms of every
    // pair of massTransferPairs() into the per-phase diagonal/source.
    void addMassTransferEnergy(std::vector<Array<scalar>>& tD, std::vector<Array<scalar>>& tS) const;
    // contErrs.H.
    void continuityErrors(int i);
    // (fvOptions(alpha, rho) & rho) of phase i, the option mass source per
    // unit volume; false (m untouched) when no active option applies.
    bool phaseOptionMass(int i, Array<scalar>& m);
    // pEqnComp_i -= (fvOptions(alpha_i, rho_i) & rho_i)/rho_i, into the
    // source s of the compressibility part.
    void addOptionMassToPressure(int i, Array<scalar>& s);
    // UEqns.H for one phase (stored in UEqn_[i]).
    // Multiphase mode: vmOther = sum Vm DDtU_other and vmMrfOther = sum Vm
    // (Omega x U_other) over the pairs (otherwise the other phase's DDtU).
    void assembleMomentum(int i, const Array<scalar>& Kd, const Array<scalar>& Vm, bool finalIter,
                          const Array<Vec3>* vmOther = nullptr, const Array<Vec3>* vmMrfOther = nullptr);
    // EEqns.H (both phases assembled, then solved).
    void solveEnergy(bool finalIter);
    // pEqn.H. Kd: the drag of the momentum equations.
    void correctPressure(const fv::volScalarField& Kd, bool finalIter);
    // faceMomentum yes (reacting two-phase cases): pUf/pEqn.H, and the face
    // drag and virtual-mass coefficients (Kdf, Vmf: blended, zero on the
    // faces where phase 1's flux is fixed).
    void correctPressureFace(bool finalIter);
    // The rest of a PIMPLE outer corrector with faceMomentum: pUf/UEqns.H,
    // EEqns.H, pUf/pEqn.H, correctKinematics, turbulence.
    void stepFaceMomentum(bool finalIter, const io::Dictionary& pimple);
    void faceDragCoefficient(fv::surfaceScalarField& Kdf) const;
    // faceMomentum yes in twoPhaseEulerFoam cases (v1912 pUf): the outer
    // corrector after the continuity errors, and its pressure corrector.
    void stepFaceMomentumTwoPhase(bool finalIter);
    void correctPressureFaceTwoPhase(bool finalIter);
    // pUf/DDtU.H: (phi_i - phi_i.oldTime())/deltaT after each pressure
    // corrector (zero before the first).
    std::array<Array<scalar>, 2> ddtPhi_;
    void faceVirtualMassCoefficient(fv::surfaceScalarField& Vmf) const;
    // byDt(phi_i - phi_i.oldTime()), cached as MovingPhaseModel::DUDtf
    // (recomputed by correctKinematics once it exists).
    const Array<scalar>& faceDUDt(int i);
    void refuseFaceMomentum() const;
    // max(surfaceSum|phi|, surfaceSum|phi_i|) Courant number.
    void courantMultiphase(scalar& mean, scalar& co) const;
    void phaseCompressibility(int i, Array<scalar>& diag, Array<scalar>& source, bool finalIter) const;
    // PIMPLE transonic yes: the compressibility parts are whole matrices
    // (transonicComp_), see phaseCompressibility.
    bool transonic_ = false;
    mutable std::vector<std::unique_ptr<fv::fvScalarMatrix>> transonicComp_;
    void transonicCompressibility(int i, Array<scalar>& diag, Array<scalar>& source, bool finalIter) const;
    std::unique_ptr<fv::fvScalarMatrix> transonicPressureMatrix(const fv::fvScalarMatrix& incomp,
                                                                const std::vector<const Array<scalar>*>& sources,
                                                                bool incompFirst) const;
    // (pEqnComp_i & p_rgh) of the parts from phaseCompressibility.
    Array<scalar> compressibilityApply(int i, const Array<scalar>& diag, const Array<scalar>& source) const;
    void updateKineticEnergy(int i);
    // OpenFOAM v2412's reactingEulerFoam keeps each phase's K: built from U
    // (boundary included) at its first use in the energy equation, then
    // only its cell values follow U, and its old level is the previous
    // step's K (v1912 rebuilds K at every use).
    bool k2412() const;
    void createK2412(int i);
    std::vector<bool> k2412Created_;
    // DDtU.H.
    void lazyFirstKinematics();
    // u0: the old velocity to use instead of U's (a Crank-Nicolson restart's
    // createDDtU.H, which sees U_0).
    void substantiveDerivative(int i, bool mrf = true, const Array<Vec3>* u0 = nullptr);
    // p_rgh = p - rho gh on cells and the boundary faces that take
    // assignments.
    void pRghFromP();
    // The fields a phase's turbulence model reads (alpha rho, nu), from the
    // current fraction and thermo.
    void updateTurbulenceInputs(int i);
    // The phase's effective kinematic viscosity nut + nu (or nu, laminar)
    // into o (cells and boundary faces).
    void phaseNuEff(int i, fv::volScalarField& o) const;
    // mut = rho nut of the phase (zero when laminar), cells and faces.
    void phaseMut(int i, fv::volScalarField& o) const;
    // mixtureKEpsilon (both phases; phase 1 is the gas): the coupled
    // mixture k and epsilon equations, then the phases' fields from them.
    // thermalPhaseChangeTwoPhaseSystem (reacting_phase_change.cpp): the
    // saturation model, the two-resistance heat transfer of each side of the
    // interface (heatTransfer.<phase>), the interface temperature Tf and the
    // interfacial mass transfer iDmdt (into pcPhase1_, the pair's first
    // phase as v1912 stores it).
    void readThermalPhaseChange(const io::Dictionary& pp, const std::string& src);
    void readSaturation(const io::Dictionary& pp, const std::string& src);
    void readSideHeatTransfer(const io::Dictionary& pp, const std::string& src);
    void sideHeatTransferK(int side, scalar residualOverride, Array<scalar>& K) const;
    // multiComponentPhaseModel: the species equations (YEqns.H) and the
    // composition correction of correctThermo.
    void solveSpecies(bool finalIter);
    void correctComposition(int i);
    // ReactingPhaseModel::correctThermo's reaction->correct().
    void correctPhaseReaction(int i);
    // EDC::correct of a reacting phase (kappa, chemistry over tauStar).
    void correctPhaseEDC(int i);
    void saturationTemperature(Array<scalar>& Tsat) const;
    void initInterfaceThermo();
    void correctInterfaceThermo();
    void initPairInterfaceThermo();
    void correctPairInterfaceThermo();
    // The heat transfer matrix of phase i (diagonal hD and source hS, as
    // OpenFOAM's heatTransfer()[phase]).
    void phaseChangeHeatTransfer(int i, Array<scalar>& hD, Array<scalar>& hS);
    // dmdts()[i]: the mass transfer into phase i (cells).
    void phaseChangeDmdt(int i, Array<scalar>& dmdt, bool accumulate = false) const;
    // interfaceCompositionPhaseChangeTwoPhaseSystem
    // (reacting_interface_composition.cpp): the interface composition
    // (saturated) and mass transfer (spherical, Frossling) models,
    // the species sources of massTransfer() (Su + Sp Y, kept per model and
    // specie), the Newton update of Tf and iDmdt = sum (Su + Sp Y).
    void readInterfaceComposition(const io::Dictionary& pp, const std::string& src);
    void massTransferK(std::size_t pair, int side, Array<scalar>& K) const;
    void compositionSources();
    void addCompositionTransfer(int i, label k, fv::fvScalarMatrix& M) const;
    void updateCompositionDmdt();
    void correctCompositionInterfaceThermo();
    void resolveCompositionSpecies();
    void updateDpdt();
    void correctDiameters();
    void correctLinearTsubDiameter(int i);
    void correctLinearTsubDiameters();
    void createPhaseAlphat(int i);
    void correctEnergyTransport(int i);
    void readPhaseChangeWall(int i, label patch, const io::Dictionary& d, bool boiling);
    void phaseChangeWallAlphat(int i, PhaseChangeWall& w);
    // ThermalPhaseChangePhaseSystem wDmdt/wMDotL from the wall functions'
    // dmdt and mDotL (in correctInterfaceThermo), and the pair's total
    // dmdt = iDmdt + wDmdt that momentum, energy and pressure use.
    void correctWallPhaseChange();
    void initWallPhaseChange();
    void initPairWallPhaseChange();
    // alphat.<phase>'s file data with the wall functions' state entries
    // (dmdt, dDep, qQuenching, alphatConv) as they stand.
    io::FieldData alphatWriteData(int i) const;
    const scalar* pairDmdt() const { return pcp().wall ? pcp().dmdt.data() : pcp().iDmdt.data(); }
    void correctPhaseTurbulence(bool final);
    void correctMixtureKEpsilon(bool finalIter);
    // Ct2 = (1 + (Ct0 - 1) exp(-f(alpha_g)))^2, the gas-to-liquid turbulence
    // response, on cells and boundary faces.
    void mixtureCt2(fv::volScalarField& out);
    // The Lahey bubble-induced production, per cell.
    void mixtureBubbleG(Array<scalar>& out) const;
    // OpenFOAM 13 mixtureKEpsilon: the pair of phases 0 (gas) and 1
    // (liquid), with k the index of its (gas in liquid) models; nullptr
    // without one.
    const MPair* of13MixturePair(int& k) const;
    // continuousGasKEqn / NicenoKEqn of phase i: the k equation's coupling
    // source and the added viscosity of NicenoKEqn and SmagorinskyZhang
    // (cells and boundary faces).
    void phaseKEqnSource(int i, Array<scalar>& su, Array<scalar>& sp) const;
    // pPrime of phase i (phasePressure; zero otherwise), cells and boundary
    // faces (0 there).
    void phasePPrime(int i, fv::volScalarField& out) const;
    bool hasPhasePressure() const;
    // kineticTheory of phase i: the granular temperature equation, then the
    // particle, bulk and frictional viscosities (OpenFOAM's correct()).
    void correctKineticTheory(int i, bool finalIter);
    void equilibriumTheta(int i, const fv::volScalarField& alpha, const fv::volScalarField& gs0,
                          const fv::volScalarField& da, const fv::volTensorField& gradU);
    // Its share of the momentum equation, OpenFOAM's divDevRhoReff:
    // -laplacian(rho nut, U) - div(rho nut dev2(T(grad U)) + rho lambda div(phi) I).
    void kineticTheoryStress(int i, fv::fvVectorMatrix& M);
    void nicenoNutExtra(int i, fv::volScalarField& extra) const;
    // LaheyKEpsilon / continuousGasKEpsilon of phase i: the k (epsEqn
    // false) or epsilon sources, and continuousGasKEpsilon's nutEff.
    // fixedMultiPhaseHeatFlux on a wall of phase i's temperature.
    void multiPhaseHeatFlux(int i, fv::FixedMultiPhaseHeatFluxPatchField& pf) const;
    // Tsat(p) of the saturation model for n pressures.
    void saturationTemperature(const scalar* p, label n, scalar* Tsat) const;
    void phaseKEpsilonSource(int i, bool epsEqn, Array<scalar>& su, Array<scalar>& sp) const;
    void continuousGasNutEff(int i);

    // Public (not protected/private) for nvcc's device lambdas, as above.
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    // Crank-Nicolson: the ddt0(...) fields and the <field>_0 files OpenFOAM
    // writes (replacing the generic old-time output), and their restart.
    void appendOldTimeData(std::vector<io::FieldData>& data) const override;
    void readExtraRestartOldTimes() override;
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    bool populationBalanceView(const std::string& name, functionObjects::PopulationBalanceView& out) const override;
    bool phaseForceFields(const std::string& phase, std::vector<io::FieldData>& out) override;
    // phaseForces of an N-phase (reactingMultiphaseEulerFoam) case.
    void phaseForceFieldsN(int p, std::vector<io::FieldData>& out);
    void initFields();
    class PhaseServices;
    void courant(scalar& mean, scalar& max) const;
    void setRDeltaT();

private:
    // OpenFOAM 13: the phases' thermal conductivities kappa.<phase>,
    // computed when a function object looks them up.
    std::map<std::string, std::unique_ptr<fv::volScalarField>> of13PhaseKappa_;
    void readPhaseProperties();
    void readPhase(Phase& ph, const io::Dictionary& d);
    void readInterfacialModels(const io::Dictionary& d);
    void readAlphaSettings();
    void storeStepOldTimes();
    void createPhaseTurbulence();
    void setDeltaT(bool initial, scalar co);

    std::vector<Phase> phases_ = std::vector<Phase>(2);
    std::vector<MPair> mpairs_;
    // 0 drag, 1 virtual mass, 2 heat transfer, 3 lift, 4 wall lubrication,
    // 5 turbulent dispersion, 6 mass transfer.
    MBlending mblending_[8];
    scalar deltaN_ = 0;
    bool reacting_ = false;
    // Set while the phase-system constructor state is built (reacting
    // isothermal d is still its d0 initial value there).
    bool ctorDiameters_ = false;
    bool deferFirstDUDt_ = false;  ///< CN: phase 1's first DUDt after its momentum matrix
    /// CN, reactingMultiphaseEulerFoam: per phase, the virtual-mass
    /// coefficient of each pair's fvm::ddt(U) in OpenFOAM's order (every
    /// one advances ddt0(U)).
    std::vector<std::vector<Array<scalar>>> cnVmUses_;
    Array<Vec3> cnVmZ_;
    /// CN, reactingMultiphaseEulerFoam, first outer corrector of a run:
    /// ddt0(U) after each fvm::ddt(U) that comes before the phase's lazy
    /// first DUDt (which then advances ddt0(U) once more).
    std::vector<std::vector<Array<Vec3>>> cnZSnap_;
    // Public through popBal13PcRate: nvcc needs an extended __device__
    // lambda's enclosing function, and the types it names, to be.
public:
    // OpenFOAM 13 populationBalanceModel with one velocity group: size
    // groups x = pi/6 dSph^3 (spherical shape), coalescence
    // AdachiStuartFokkink, breakup Kusters with Laakkonen daughters.
    struct PopBal13 {
        bool on = false;
        std::string name;
        int phase = -1, cont = -1;  // phase: the first velocity group's
        std::vector<scalar> dSph, x;
        // The velocity groups (their phases, in phase order) and each size
        // group's phase; the groups of velocity group g are
        // [vgBegin[g], vgBegin[g + 1]).
        std::vector<int> vgs, gph;
        std::vector<std::size_t> vgBegin;
        // Interfaces of two velocity groups (a < b, phaseInterface order):
        // the mass transfer rates into phase a of coalescence and breakup
        // (dmdtf) and of the expansion across the groups' boundary.
        struct Iface {
            int a = -1, b = -1;
            // modelSource: the growth across a velocity group's end
            // (populationBalanceModel::modelSourceDmdtfs).
            Array<scalar> dmdtf, expansion, modelSource;
            bool hasModelSource = false;
        };
        std::vector<Iface> ifaces;
        // populationBalanceSystem::dmdts() per phase (empty: none), as of
        // the last solve.
        std::vector<Array<scalar>> dmdt;
        // More than one velocity group: alphas = sum max(alpha, ra), the
        // Sauter mean diameter and the mean velocity, from the last correct.
        std::unique_ptr<fv::volScalarField> alphas, dsm;
        std::unique_ptr<fv::volVectorField> U;
        std::vector<std::unique_ptr<fv::volScalarField>> f;
        std::vector<io::FieldData> fData;
        // shapeModel fractal (every velocity group): per size group the
        // fractal dimension Df and prefactor alphaC, the surface area to
        // volume ratio kappa<i>.<phase>, its coalescence and breakup source
        // (the shape model's src) and the collision diameter dColl (the
        // group's d(), updated by its correct()).
        bool fractal = false;
        std::vector<scalar> Df, alphaC;
        std::vector<std::unique_ptr<fv::volScalarField>> kappa;
        std::vector<io::FieldData> kappaData;
        std::vector<Array<scalar>> kappaSu, dColl;
        // KochFriedlanderSintering (fvModels): tau = Cs dp^n T^m exp(Ta/T
        // (1 - dpMin/dp)), dp = 6/max(6/dSph, kappa).
        struct Sintering {
            std::string name;
            scalar Cs = 0, n = 0, m = 0, Ta = 0, dpMin = 0;
        };
        std::vector<Sintering> sintering;
        // Phase change into or out of a velocity group phase (OpenFOAM 13
        // fvSpecificSource with the size groups' `sources`): per model, the
        // phase-change entry's index, each group's share eta_i of the rate
        // (distributionSizeGroup: etaV(i, distribution), fixedValue
        // distributions) and, fractal, kappa's uniformValue
        // (uniformFixedValueSurfaceAreaVolumeRatio: eta_i uniformValue).
        struct PcSource {
            std::size_t pc = 0;
            // The size groups' source: distributionSizeGroup (eta_i) or
            // interfacialGrowthSizeGroup (growth: the surface-weighted moving
            // of volume between neighbouring groups); kappa's:
            // uniformFixedValueSurfaceAreaVolumeRatio (kappaValue) or
            // ParkRogakSurfaceAreaVolumeRatio (parkRogak, with growth).
            bool growth = false, parkRogak = false;
            // nucleationSizeGroup (wallBoiling): eta_i of each cell's
            // nucleation volume pi/6 d^3 (OpenFOAM's etaV(i, v), not
            // normalised over the velocity group).
            bool nucleation = false;
            // growth: the weight normalisation W (OpenFOAM 13's stored
            // <phase>:<model>:w, computed at its first use in a time step).
            // W per velocity group (OpenFOAM's <phase>:<model>:w).
            mutable std::vector<Array<scalar>> W;
            mutable std::vector<long long> wTimeIndex;
            std::vector<scalar> eta;
            std::vector<std::shared_ptr<fv::Function1<scalar>>> kappaValue;
        };
        std::vector<PcSource> pcSources;
        bool pcBuilt = false;
        // Coalescence models in the order given (their rates are summed):
        // 0 AdachiStuartFokkink, 1 LehrMilliesMewes, 2 PrinceBlanch,
        // 3 DahnekeInterpolation (Brownian and ballistic collisions, with the
        // gas mean free path from sigma and the Cunningham A1-A3).
        struct Coalescence {
            int type = 0;
            scalar uCrit = scalar(0.08), alphaMax = scalar(0.6);
            scalar C1 = scalar(0.356), h0 = scalar(1e-4), hf = scalar(1e-8);
            bool turbulence = false, buoyancy = false, laminarShear = false;
            scalar sigma = 0, A1 = scalar(2.514), A2 = scalar(0.8), A3 = scalar(0.55);
        };
        std::vector<Coalescence> coalescence;
        struct Kusters {
            scalar B = 0, dP = 0, kc = 1, Df = 0, C4 = 18.25;
            std::vector<std::vector<scalar>> nik;  // nik[k][i], i <= k
        };
        std::vector<Kusters> kusters;
        int lehrBinary = 0;  // LehrMilliesMewes binary breakup models
        // Binary breakup: delta[i][j] (section i, parent j) and the
        // (parent, daughter) pairs in OpenFOAM 13's order.
        std::vector<std::vector<double>> delta;
        std::vector<std::pair<std::size_t, std::size_t>> binaryPairs;
        std::vector<Array<scalar>> Su, Sp;             // per group, cell values
        std::vector<Array<scalar>> expansion, dilErr;  // per phase
        long counter = 0;
    };
    // The phase-change rate S (kg/m^3/s, + into the phase) of model q of
    // pcSources for phase p (empty when the model does not touch it).
    // interfacialGrowthSizeGroup (q = 2) of size group i: the source and
    // internal coefficients of f_i's equation (kappa: of kappa_i's, with
    // ParkRogakSurfaceAreaVolumeRatio values), from the current f.
public:  // holds extended __device__ lambdas (nvcc needs public access)
    void popBal13GrowthCoeffs(const PopBal13::PcSource& q, std::size_t i, const Array<scalar>& S, bool kappa,
                              Array<scalar>& sc, Array<scalar>& ic) const;
    bool popBal13PcRate(const PopBal13::PcSource& q, int p, Array<scalar>& S) const;
    // nucleationSizeGroup: the wallBoiling model's d() (the vapour's
    // diameter where no wall boils into the cell, else the rate-weighted
    // departure diameters of its boiling wall faces) as the cells' eta_i.
    void popBal13NucleationEta(const PopBal13::PcSource& q, std::size_t i, Array<scalar>& eta) const;
    // The velocity group of size group i, and the growth weight
    // normalisation W of phase change source q over velocity group g.
    std::size_t popBal13Vg(std::size_t i) const;
    const scalar* popBal13GrowthW(const PopBal13::PcSource& q, std::size_t g) const;
    // populationBalanceModel::modelSourceRhoSus(i): the growth into size
    // group i across its velocity group's first (first) or last (second)
    // end, from the last phase change that adds to the other group's phase
    // and whose source on f_i is a growth source. False: neither.
    bool popBal13ModelSourceRhoSus(std::size_t i, Array<scalar>& first, bool& hasFirst, Array<scalar>& second,
                                   bool& hasSecond) const;
    // populationBalanceSystem::heatTransfer() of phase i (addDmdtHefs of the
    // interfacial, expansion and model-source rates), into heEqn.
    void addPopBal13Energy(int i, fv::fvScalarMatrix& M) const;

private:
    PopBal13 pb13_;
    // populationBalanceTwoPhaseSystem: one population balance with one
    // velocity group (the phase whose diameterModel is velocityGroup).
    struct PopulationBalance {
        bool on = false;
        std::string name;
        int phase = -1, cont = -1;  // phase: the first velocity group's
        scalar formFactor = 0;
        // The velocity groups (phases with a velocityGroup diameter, in
        // phase order): f.<phase>.<name> (the size groups' patch types) and
        // the group's dmdt (sum rho (Su - SuSp f) of its size groups).
        struct VelocityGroup {
            int phase = -1;
            io::FieldData fData;
            std::unique_ptr<fv::volScalarField> fField;
            Array<scalar> dmdt;
            bool initialised = false;
        };
        std::vector<VelocityGroup> vgs;
        struct Group {
            std::string name;
            scalar d = 0, x = 0, value = 0;
            int vg = 0;  // its velocity group
            io::FieldData data;
            std::unique_ptr<fv::volScalarField> f;
            Array<scalar> f0;
        };
        // pDmdt of every unordered phase pair (phase a gains from phase b),
        // named phasePair::name() of v1912's stored pair; only pairs of two
        // velocity groups get non-zero values.
        struct MassPair {
            int a = 0, b = 0;
            std::string name;
            Array<scalar> m;
        };
        std::vector<MassPair> pDmdt;
        // More than one velocity group: alpha.<name> (sum max(alpha,
        // residualAlpha)), d.<name> and U.<name>, zero until the end of the
        // first solution as in v1912.
        std::unique_ptr<fv::volScalarField> alphas, dsm;
        std::unique_ptr<fv::volVectorField> U;
        std::vector<Group> groups;
        // Submodels in list order: type and coefficients.
        //   coalescence: 0 CoulaloglouTavlarides (C1, C2), 1 constant (rate),
        //     2 hydrodynamic, 3 Luo (beta, C1), 4 PrinceBlanch (C1, h0, hf;
        //     turbulence, buoyancy), 5 LehrMilliesMewes (uCrit, alphaMax)
        //   breakup: 0 exponential (C, exponent), 1 powerLaw (power),
        //     2 LaakkonenAlopaeusAittamaa (C1, C2, C3); daughters 0
        //     uniformBinary, 1 LaakkonenAlopaeusAittamaaDsd (nik[k][i])
        //   binary breakup: 0 LuoSvendsen (C4, beta, minEddyRatio), 1
        //     LehrMilliesMewes, 2 powerLawUniformBinary (power)
        //   drift: 0 densityChange, 1 constantDrift, 2 phaseChange (pairs;
        //     flag1 numberWeighted; W per pair)
        //   nucleation: 0 constant (departure diameter), 1 wallBoiling
        struct Model {
            int type = 0;
            std::array<scalar, 3> c{};
            bool flag1 = false, flag2 = false;
            int dsd = 0;
            std::vector<std::vector<scalar>> nik;
            std::vector<std::pair<std::string, std::string>> pairs;
            std::vector<Array<scalar>> W;
        };
        std::vector<Model> coalescence, breakup, binaryBreakup, drift, nucleation;
        std::vector<std::vector<scalar>> delta;  // binary breakup: delta[i][j]
        Array<scalar> gammaQz, gammaQ5by11;      // LuoSvendsen: Q(5/11, z), z = 0, 0.01, ...
        // correct(): LuoSvendsen's Kolmogorov length, constantDrift's number
        // density sum f alpha/x.
        Array<scalar> kolmogorov, numberDensity;
        label sourceUpdateCounter = 0;
        std::vector<Array<scalar>> Su, SuSp;
    };
    void initPopulationBalanceGlobals();
    // phaseChange drift: the phase-change pair of two named phases.
    int popBalPcPair(const std::pair<std::string, std::string>& names) const;
    // The pair of the velocity-group phase i with the continuous phase:
    // virtual mass present, its Cvm (constantCoefficient) and Lamb flag, and
    // the surface tension.
    bool popBalHasVm(int i) const;
    scalar popBalCvm(int i) const;
    bool popBalVmLamb(int i) const;
    scalar popBalSigma(int i) const;
    PopulationBalance popBal_;
    bool turbulenceEveryOuter_ = false;
    std::function<void(int)> beforeEnergyBoundaries_;
    void updatePhaseEnergyBoundaries(int i);
    bool firstKinematics_ = true;  ///< reacting: DUDt and K not evaluated yet this run
    bool multiphaseSystem_ = false;
    io::FieldData pData_, dgdtData_;
    std::unique_ptr<fv::volScalarField> rho_;
    Array<scalar> dgdt_;
    scalar pMin_ = 0;
    scalar pMax_ = std::numeric_limits<scalar>::max();  // OF13 limitPressure max
    // Surface tension of the pair (IATE).
    scalar sigma_ = 0;
    // p_rgh's old level: OpenFOAM stores it the first time the pressure
    // equation asks for it, after p_rgh = p - rho gh of the first corrector.
    Array<scalar> pRghOld_;
    // The first fluid.correct() has set the isothermal diameters (before
    // it OpenFOAM 13's isothermal d is its d0).
    bool diametersCorrected_ = false;
    // Crank-Nicolson (twoPhaseEulerFoam): the ddt scheme is CrankNicolson,
    // and the old-old levels of p_rgh and p.
    bool cn_ = false;
    OldOld<scalar> pRgh00_, p00_;
    bool hasPRghOld_ = false;
    // reactingEulerFoam's dpdt (enthalpy phases) and p.oldTime().
    Array<scalar> dpdt_, pOld_;
    bool hasPOld_ = false;
    std::vector<std::unique_ptr<fv::fvVectorMatrix>> UEqn_ = std::vector<std::unique_ptr<fv::fvVectorMatrix>>(2);
    label nAlphaSubCycles_ = 1, nAlphaCorr_ = 1;
    bool alphaSubCyclesFunction_ = false;                    // Foundation nSubCycles not a plain count
    std::unique_ptr<fv::Function1<scalar>> of13NSubCycles_;  // OF13 nSubCycles(CoNum)
    fv::mules::Controls mulesControls_;

    // Interfacial models. Pair index: 0 = phase 1 in phase 2, 1 = phase 2
    // in phase 1; drag also has the segregated model of the unordered pair.
    struct Blending {
        scalar maxFull[2] = {0, 0}, maxPart[2] = {0, 0};
        // none: f1 = (phase 2 is not the continuous phase), f2 = (phase 1
        // is), uniform.
        bool none = false;
        scalar f1 = 0, f2 = 0;
        // hyperbolic: transitionAlphaScale, and minContinuousAlpha
        // (reacting) or maxDispersedAlpha (twoPhaseEulerFoam) per phase in
        // maxFull.
        bool hyperbolic = false;
        scalar scale = 0;
    };
    // Blending per model: 0 drag, 1 virtual mass, 2 heat transfer, 3 lift,
    // 4 wall lubrication, 5 turbulent dispersion, 6 mass transfer.
    std::array<Blending, 8> blending_;
    std::array<DragModel, 2> drag_;
    bool segregated_ = false;
    scalar segM_ = 0, segN_ = 0;
    std::array<bool, 2> vmPresent_{false, false};
    std::array<scalar, 2> Cvm_{0, 0};
    // Lamb virtual mass (Cvm from the aspect ratio) per ordered pair.
    std::array<bool, 2> vmLamb_{false, false};
    // Heat transfer model per ordered pair (MPair::htType) and its Nu.
    std::array<int, 2> htType_{0, 0};
    std::array<scalar, 2> htNu_{0, 0};
    std::array<bool, 2> htPresent_{false, false};
    // mixtureKEpsilon's mixture fields (OpenFOAM creates them at the first
    // correct; km and epsilonm are read when the start time has them).
    struct MixtureTurbulence {
        bool on = false, initialised = false;
        io::FieldData kmData, epsmData;
        std::unique_ptr<fv::volScalarField> km, epsm, Ct2, rhom;
        std::unique_ptr<fv::surfaceScalarField> phim;
        // OpenFOAM 13: epsilonm's epsilonmWallFunction patches.
        std::vector<std::string> wallPatches;
    };
    MixtureTurbulence mixture_;
    std::array<scalar, 2> htResidualAlpha_{0, 0};
    // Aspect ratio model per ordered pair.
    std::array<AspectModel, 2> aspect_;
    std::array<ForceModel, 2> lift_, wallLub_, turbDisp_;
    // Reacting cases: v1912's orientation of the lift [0] and wall
    // lubrication [1] force (see MPair::forceSign) and the phase whose
    // fixed fluxes zero it.
    std::array<scalar, 3> forceSign_{1, 1, 1};
    std::array<int, 3> forceFixedPhase_{0, 0, 0};
    bool tdStoredSecond_ = false;
    // thermalPhaseChangeTwoPhaseSystem.
    struct SideHeatTransfer {
        bool present = false;
        int type = 0;  // 0 RanzMarshall, 1 spherical, 2 constantNu
        scalar residualAlpha = 0;
        scalar Nu = 0;
    };
    bool thermalPhaseChange_ = false, phaseChange_ = false;
    // 0 constant, 1 Antoine, 2 function1 (a linear table), 3 polynomial
    // (satY_ = its 8 coefficients)
    int saturationType_ = 0;
    scalar Tsat_ = 0, satA_ = 0, satB_ = 0, satC_ = 0;
    Array<scalar> satX_, satY_;  // function1: the table's points
    scalar iDmdtRelax_ = 1;
    // The phase-change pairs (the two-resistance heat transfer pairs; one in
    // two-phase cases): v1912's stored pair (phase1 a, phase2 b), its
    // heatTransfer.<phase> side models [a side, b side][a dispersed, b
    // dispersed], the interface temperature Tf, the interfacial mass transfer
    // iDmdt (into a), the wall-boiling wDmdt and wMDotL (wall: a boiling wall
    // feeds the pair) and dmdt = iDmdt + wDmdt. The per-pair functions work
    // on pcPairs_[pcCur_].
    struct SideMassTransfer {
        bool present = false;
        int type = 0;  // 0 spherical, 1 Frossling
        scalar Le = 1;
    };
    struct PcPair {
        int a = 0, b = 1;
        int mpair = -1;
        std::string name;
        std::array<std::array<SideHeatTransfer, 2>, 2> side{};
        // Interface composition: massTransfer.<phase> models, [side (0 a,
        // 1 b)][dispersed phase (0 a, 1 b)].
        std::array<std::array<SideMassTransfer, 2>, 2> sideMT{};
        Array<scalar> iDmdt, Tf, wDmdt, wMDotL, dmdt;
        bool wall = false;
    };
    std::vector<PcPair> pcPairs_ = std::vector<PcPair>(1);
    // phaseTransfer deposition pairs: a = phase 1 of the stored pair;
    // rDmdt is the model's mass transfer into a, pairDmdt the same with the
    // sign v1912's rDmdt(key) gives it (-1 when the table names the pair in
    // the other order).
    struct DepositionPair {
        // blend1: phase 1 of the blended model (the table's key order).
        int a = 0, b = 1, droplet = 0, surface = 1, blend1 = 0;
        scalar efficiency = 0, keySign = 1;
        Array<scalar> rDmdt, pairDmdt;
    };
    std::vector<DepositionPair> deposition_;
    std::size_t pcCur_ = 0;
    PcPair& pcp() { return pcPairs_[pcCur_]; }
    const PcPair& pcp() const { return pcPairs_[pcCur_]; }
    // Wall boiling (an alphatWallBoiling patch on any phase), the near-wall
    // distance per boundary face.
    bool wallPhaseChange_ = false;
    Array<scalar> wallY_;
    // interfaceCompositionPhaseChangeTwoPhaseSystem.
    bool interfaceComposition_ = false;
    int nInterfaceCorrectors_ = 1;
    // One model of an ordered pair "(phase in other)": the phase's side.
    struct CompositionModel {
        int phase = 0, other = 1;
        std::size_t pair = 0;             // in pcPairs_
        std::vector<std::string> names;   // the species
        std::vector<label> species;       // in the phase's thermo
        std::vector<label> otherSpecies;  // in the other phase's thermo, or -1
        scalar Le = 1;
        // 0 saturated, 1 Henry (k per specie), 2 Raoult (a saturated
        // model per specie, times the specie in the other phase).
        int kind = 0;
        std::vector<scalar> k;
        // saturated: 0 ArdenBuck, 1 Antoine, 2 AntoineExtended, 3 constant.
        int sat = 0;
        scalar A = 0, B = 0, C = 0, D = 0, E = 0, F = 0, pSat = 0;
        // Raoult, nonRandomTwoLiquid: the saturation pressure model of each
        // specie (type, then A B C D E F pSat).
        std::vector<std::array<scalar, 8>> subSat;
        // nonRandomTwoLiquid: per specie alpha, beta, the interaction
        // (saturation) model, and the activity coefficient gamma (cells;
        // 1 until the first update).
        std::vector<scalar> nrtlAlpha, nrtlBeta;
        std::vector<std::array<scalar, 8>> interSat;
        std::vector<Array<scalar>> gamma;
        // massTransfer(): Su, Sp and the explicit transfer Su + Sp Y.
        std::vector<Array<scalar>> Su, Sp, Ex;
    };
    std::vector<CompositionModel> compModels_;
    // Wall distance and nearest-wall normal (cells, then boundary faces),
    // for wall lubrication.
    std::unique_ptr<fv::volScalarField> yWall_;
    std::unique_ptr<fv::volVectorField> nWall_;
    // Boundary-face indices of the wall patches, built on first use.
    std::unique_ptr<Array<label>> wallBoundaryFaces_;
    // pairForce with zeroInNearWallCells in a decomposed run: the processor
    // ghosts of the force before the wall cells were zeroed (else empty).
    mutable std::vector<Vec3> unzeroedProcGhosts_;
    // implicitPhasePressure: the particle-pressure diffusivity
    // Df1 + Df2 of the last pressure corrector (faces), once there is one.
    bool implicitPhasePressure_ = false;
    std::unique_ptr<fv::surfaceScalarField> pPrimeByA_;
    // faceMomentum: the face drag and virtual mass of the momentum
    // equations (momentumTransfer's Kdfs_, Vmfs_) and DUDtf.
    bool faceMomentum_ = false;
    // Local time stepping (ddtSchemes default localEuler; the reacting
    // solvers): the per-cell 1/deltaT "rDeltaT" (setRDeltaT.H, before each
    // time step) and with faceMomentum its face interpolate rDeltaTf.
    bool lts_ = false;
    std::unique_ptr<fv::volScalarField> rDeltaT_;
    // Decomposed local time stepping: the processor patches for fvc::smooth.
    std::vector<parallel::ProcessorPatch> ltsProcs_;
    Array<scalar> rDeltaTf_;
    void refuseLocalTimeStepping() const;
    RDt rdt() const {
        RDt r;
        r.dt = static_cast<scalar>(time_->deltaT());
        r.s = scalar(1) / r.dt;
        if (lts_) {
            r.c = rDeltaT_->internal().data();
            r.b = rDeltaT_->boundary().data();
        }
        return r;
    }
    // reactingMultiphaseEulerFoam: PIMPLE partialElimination.
    bool partialElimination_ = false;
    // OpenFOAM 13 multiphaseEuler (stepOf13): on, the reference phase
    // (-1: none), the alpha controls and the PIMPLE switches, and the drag
    // coefficients of the last invADVs (dragCorrection).
    bool of13_ = false;
    const io::Entry* referencePhaseEntry_ = nullptr;
    int of13Reference_ = -1;
    // Fixed-patch face masks of the phase fractions and velocities, cached
    // with the per-patch flags they were built from.
    std::vector<char> of13AlphaFixedSig_, of13UFixedSig_;
    std::vector<Array<scalar>> of13FixedB_, of13UFixed_;
    // OpenFOAM 14: per phase, 1 on boundary faces where its flux is fixed at 0.
    std::vector<Array<scalar>> of14ZeroFluxB_;
    Array<scalar> of13AllFixedB_;
    bool of13MulesCorr_ = false, of13Clip_ = true, of13DragCorrection_ = false, of13VmDdtCorrection_ = false;
    // OpenFOAM 13: the first step's old U boundary values are the evaluated ones.
    bool of13U0BEvaluated_ = false;
    // OpenFOAM 13 pressureReference: when every phase is incompressible and
    // p_rgh has no fixed level (-1 otherwise).
    label of13PRefCell_ = -1;
    scalar of13PRefValue_ = 0;
    scalar of13MulesCorrRelax_ = scalar(0.5), of13VDotResidualAlpha_ = scalar(1e-4);
    fv::mules::Controls of13Mules_;
    std::vector<std::unique_ptr<fv::volScalarField>> of13Kd_;
    // implicitPhasePressure: 1/As of each phase from the last pressure
    // corrector (empty before the first), and the phase-pressure solver.
    std::vector<std::unique_ptr<fv::volScalarField>> of13rAs_;
    std::unique_ptr<linalg::LinearSolver> of13PPSolver_;
    bool alpha1OldEvaluated_ = false;
    std::unique_ptr<fv::surfaceScalarField> KdfU_, VmfU_;
    std::vector<Array<scalar>> dudtf_ = std::vector<Array<scalar>>(2);
    std::vector<bool> dudtfValid_ = std::vector<bool>(2, false);
    // (UgradU_i & U_i), UgradU_i = fvm::div(phi_i, U_i) - fvm::Sp(div(phi_i), U_i).
    std::vector<Array<Vec3>> ugradUPsi_ = std::vector<Array<Vec3>>(2);
    // reactingMultiphaseEulerFoam faceMomentum: each pair's face drag and
    // virtual mass of the momentum equations (null where it has none).
    std::vector<std::unique_ptr<fv::surfaceScalarField>> mKdf_, mVmf_;
};

}  // namespace vela::solvers
