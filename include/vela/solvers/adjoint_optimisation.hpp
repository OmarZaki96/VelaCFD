// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// adjointOptimisationFoam (OpenFOAM v1912's adjoint optimisation library),
// singleRun: the primal flow (SIMPLE), the continuous adjoint flow
// (adjointSimple) of the objectives of system/optimisationDict, and the
// shape sensitivities of the chosen patches.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/models/ras.hpp"
#include "vela/solvers/adjoint_parameterisation.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class Isqp;

// A scalar list entry of the v2412 uniform files: "uniform v" when every
// value is the same (and uniformAllowed), else "nonuniform List<scalar>",
// binary when the case writes binary (the caller appends ";").
std::string v2412ScalarList(const std::vector<scalar>& v, const io::WriteOptions& o, bool uniformAllowed = true);

// updateMethod::inv: the inverse of a row-major m x m matrix.
std::vector<scalar> denseInverse(std::vector<scalar> a, std::size_t m);

class AdjointOptimisationSolver : public SimpleSolver {
public:
    AdjointOptimisationSolver(const std::string& caseDir, std::ostream& log);
    ~AdjointOptimisationSolver() override;
    int run() override;
    // `vela computeSensitivities`: run() only evaluates the objectives and
    // the sensitivities from the fields of the start time (v1912's
    // computeSensitivities utility), solving nothing but the adjoint mesh
    // movement.
    // OpenFOAM v2412 optimisationDict layout (optimisation/designVariables):
    // switches the case to the v2412 dialect before any model is built.
    static void detectV2412Layout(const std::string& caseDir);
    static void setSensitivitiesOnly(bool on) { sensitivitiesOnly_ = on; }

    // One adjointSimple iteration.
    void adjointIterate();

    // An objective of the adjoint solver (objectiveIncompressible).
    struct Objective {
        std::string name, type;
        scalar weight = 1;
        std::vector<label> patches;
        scalar J = 0;
        scalar JMean = 0;                 // with primal averaging (objective::accumulateJMean)
        std::vector<scalar> patchValues;  // PtLosses: |pt| per patch
        // Boundary derivatives, one value per boundary face (zero off the
        // objective's patches): dJ/dp, dJ/dv, dJ/dvn, dJ/dvt.
        std::vector<Vec3> dJdp, dJdv, dJdvt;
        std::vector<scalar> dJdvn;
        // force and moment with adjointkOmegaSST: dJ/dnut on the boundary
        // faces (objectiveForce/Moment::update_boundarydJdnut).
        std::vector<scalar> dJdnut;
        // force and moment: direction, reference values, the moment's
        // rotation centre; 1/denominator of the coefficient.
        Vec3 direction{}, centre{};
        scalar rhoInf = 1, denom = 1, invDenom = 1;
        scalar initVol = 0;  // partialVolume
        // Multipliers of d(Sf)/db and of dx/db taken directly (moment), one
        // per boundary face.
        std::vector<Vec3> dSdbMult, dxdbDirectMult;
        // Volume-based objectives (v2412 uniformityCellZone): the cells of
        // each zone and its statistics; the adjoint momentum source dJ/dv
        // and the multiplier of div(dx/db) per cell (empty when unused).
        std::vector<std::string> zoneNames;
        std::vector<std::vector<label>> zoneCells;
        std::vector<Vec3> zoneUMean;
        std::vector<scalar> zoneUVar, zoneVol;
        std::vector<Vec3> dJdvCell;
        std::vector<scalar> divDxDbMult;
        std::vector<scalar> dJdTMvar1Cell;     // source of the first adjoint turbulence equation
        std::vector<Tensor> gradDxDbMultCell;  // added to the flow term (powerDissipation)
        // v2412 normalisation: J and every derivative divided by normFactor
        // (the first JCycle/weight unless given).
        bool normalise = false, hasNormFactor = false;
        // target (v2412): subtracted from JCycle when the objective is a constraint.
        bool hasTarget = false;
        bool hasTargetLeft = false;  // v2412 double-sided constraint: the left bound
        scalar targetLeft = 0;
        scalar target = 0;
        scalar normFactor = 1;
        // flowRatePartition: inlet patches, target fractions, the outlet
        // fractions (patchValues) and their differences to the targets.
        std::vector<label> inletPatches;
        std::vector<scalar> targetFractions, flowRateDiff;
        scalar inletFlowRate = 0;
        // topOVolume / topOSolidVolume: target fraction, dJ/dbeta (uniform).
        std::shared_ptr<fv::Function1<scalar>> percentage;
        bool percentInDenom = true;
        scalar dJdb = 0;
    };

    // Building blocks of the adjoint boundary conditions (public: they are
    // called from the patch fields).
    // Sum over the objectives of weight * dJ/dp on patch `patchi`.
    std::vector<Vec3> normalVelocitySource(label patchi) const;
    std::vector<Vec3> tangentVelocitySource(label patchi) const;
    std::vector<scalar> pressureSource(label patchi) const;
    // Gradient of the adjoint velocity at the faces of a patch, as
    // adjointBoundaryCondition::computePatchGrad.
    // The PolyMesh face of a face in the FvMesh numbering (patch starts):
    // they differ in decomposed runs, where processor faces are internal.
    label polyFaceOf(label f) const { return ctx_->mesh().polyFaces()[static_cast<std::size_t>(f)]; }
    std::vector<Tensor> patchGradUa(label patchi) const;
    void moveDecomposable(const PolyMesh& pm, const std::vector<Vec3>& oldPoints);
    // adjointOutletVelocity::assignBoundaryValue on patch `patchi`.
    void adjointOutletVelocityValue(label patchi, Vec3* out) const;
    // adjointOutletVelocityFlux on patch `patchi`.
    void adjointOutletFluxValue(label patchi, Vec3* out) const;
    void outletFluxMomentumSource(fv::fvVectorMatrix& M) const;
    // adjointOutletPressure::updateCoeffs on patch `patchi`.
    void adjointOutletPressureValue(label patchi, scalar* out) const;
    // adjointWallVelocity::updateCoeffs.
    void adjointWallVelocityValue(label patchi, Vec3* out) const;
    // adjointFarFieldVelocity::updateCoeffs and
    // adjointFarFieldPressure::updateCoeffs.
    void adjointFarFieldVelocityValue(label patchi, Vec3* out) const;
    void adjointFarFieldPressureValue(label patchi, scalar* out) const;
    // The primal flux (face array), whose sign switches the far-field
    // conditions between inflow and outflow.
    const scalar* primalFlux() const;
    // adjointOutletNuaTilda (farField false) and adjointFarFieldNuaTilda
    // (farField true) values.
    void adjointOutletNuaTildaValue(label patchi, bool farField, scalar* out) const;
    // adjointOutletKa/Wa (farField false) and adjointFarFieldTMVar1/2
    // (farField true) values; var 1 is ka, 2 is wa.
    void adjointTMVarValue(label patchi, int var, bool farField, scalar* out) const;
    // The primal flux over all faces (host).
    const scalar* primalPhi() const;
    // fvc::grad of the primal U on the boundary faces (adjointkOmegaSST).
    std::vector<Tensor> sstPatchGradU() const;

    // Adjoint Spalart-Allmaras (adjointRASModel adjointSpalartAllmaras).
    // Fields over cells then boundary faces (nCells + nBoundaryFaces).
    struct AdjointSA {
        scalar sigmaNut = scalar(0.66666), kappa = scalar(0.41), Cb1 = scalar(0.1355), Cb2 = scalar(0.622);
        scalar Cw1 = 0, Cw2 = scalar(0.3), Cw3 = scalar(2.0), Cv1 = scalar(7.1), Cs = scalar(0.3);
        std::vector<scalar> mask;  // cells, then boundary faces
        std::vector<Tensor> gradU, msMult;
        // Decomposed runs: momentumSourceMult as a processor patch holds it
        // (OpenFOAM zeroes r and its derivatives on every patch), per cell
        // for the neighbouring processor.
        std::vector<Tensor> msMultProc;
        std::vector<SymmTensor> symmProdU;
        std::vector<Vec3> gradNuTilda;
        std::vector<scalar> Stilda, r, fw, prodDestr, Cdnut;
        bool primalChanged = true;
    };
    // Adjoint k-omega SST (v2412 adjointkOmegaSST). Fields over cells then
    // boundary faces, as the OpenFOAM member fields (calculated patches).
    struct AdjointSST {
        scalar kappa = scalar(0.41), alphaK1 = scalar(0.85), alphaK2 = 1, alphaOmega1 = scalar(0.5),
               alphaOmega2 = scalar(0.856), gamma1 = scalar(5.0 / 9.0), gamma2 = scalar(0.44), beta1 = scalar(0.075),
               beta2 = scalar(0.0828), betaStar = scalar(0.09), a1 = scalar(0.31), b1 = 1, c1 = 10;
        std::vector<scalar> zeroFirstCell;
        std::vector<label> firstCells;
        std::vector<Tensor> gradU;
        std::vector<Vec3> gradOmega, gradK;
        std::vector<scalar> S2, S, GbyNu0, CDkOmega, CDkOmegaPlus, F1, F2, alphaK, alphaOmega, beta, gamma;
        std::vector<scalar> c1F1, c2F1, c3F1, c4F1, c1Pk, c2Pk, c3Pk, c1nut, c2nut, c3nut, c1GP, c2GP;
        std::vector<scalar> dnutdomega, dnutdk, DOmegaEff, DkEff;
        // OpenFOAM class of each patch condition (isA<zeroGradient>: 0,
        // isA<fixedValue>: 1, other: 2) of k, omega, nut and U, and the
        // omegaWallFunction / nutkWallFunction patches.
        std::vector<int> kBc, omegaBc, nutBc, UBc;
        std::vector<char> omegaWF, nutkWF, kaqRWF;
        // Interpolation of the named adjointkOmegaSST terms: reverseLinear
        // unless interpolationSchemes names them.
        bool revCoeffsDiff = true, revDivDRdGradOmega = true, revDivDRdGradK = true, revSource = true;
        bool primalChanged = true;
    };

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void writeExtraFiles(const std::string& timeDir) const override;

private:
    io::Dictionary optDict_, adjointRASProperties_;
    std::string primalName_, adjointName_, managerName_;
    label primalIters_ = 0, adjointIters_ = 0;
    const io::Dictionary* primalResidualControl_ = nullptr;
    const io::Dictionary* adjointResidualControl_ = nullptr;
    // The active adjoint solver's solutionControls (momentumPredictor,
    // consistent, nNonOrthogonalCorrectors); the primal one is
    // SimpleSolver::solutionControls_.
    const io::Dictionary* adjointControls_ = nullptr;
    label primalSolveCount_ = 0;
    // The cached gradients of the instantaneous fields while the mean
    // fields stand in for them (v1912 caches grad(U), not grad(UMean)).
    std::map<std::string, fv::FieldRegistry::CachedGrad> instGradCache_;
    std::vector<Objective> objectives_;
    std::string atcModel_;
    Array<scalar> atcLimiter_;
    // Sensitivities: one entry, or the sensTypes of type multiple.
    struct SensitivitySpec {
        std::string name, type;  // name: the sensTypes entry ("" for a single type)
        std::vector<label> patches, surfacePatches;
        // The surface part (surfacePoints; the surfaceSensitivities of
        // volumetricBSplines).
        bool includeSurfaceArea = false, includePressure = true, includeGradStress = true;
        bool includeTransposeStresses = true, includeDivTerm = false, includeMeshMovement = true;
        bool includeObjective = true, includeDistance = false, writeAll = false;
        label meshMovementIters = 1000, eikonalIters = 1000;
        scalar meshMovementTolerance = 1e-6, eikonalTolerance = 1e-6, eikonalEpsilon = 0.1;
        // The objective terms of the parameterised types (SIBase/FIBase).
        bool cpObjective = true;
        // BezierFI: the Laplace solves of dx/db (dxdbSolver).
        label dxdbIters = 1000;
        scalar dxdbTolerance = 1e-7;
        // v2412 sensitivitySurface::smoothSensitivities.
        bool smooth = false;
        label smoothIters = 500;
        scalar smoothTolerance = 1e-6, smoothRadius = -1, radiusMultiplier = 10;
        std::string suffix;  // v2412 single types: appended to <solver>(E)SI
    };
    std::vector<SensitivitySpec> sensSpecs_;
    bool multipleSens_ = false;
    // Volumetric B-splines morphing boxes (dynamicMeshDict).
    std::vector<adjoint::VolBSplinesBox> boxes_;
    // Bezier parameterisation (optimisationDict/Bezier): dx/db of every
    // control point at the mesh points (dxidXj_<i> point fields), and the
    // confined directions per control point.
    label nBezier_ = 0;
    std::vector<std::vector<Tensor>> dxidXj_;
    std::vector<std::vector<char>> bezierConfine_;         // [dir][cp]
    bool includeMeshMovement_ = false;                     // some sensitivity solves the adjoint mesh movement
    std::vector<label> sensPatches_;                       // the patches of the sensitivity being computed
    std::vector<scalar> pointSensNormal_;                  // per mesh point (written when set)
    std::vector<Vec3> pointSensVec_, pointSensNormalVec_;  // with writeAllSurfaceFiles
    std::string pointSensSuffix_;
    // sensitivitySurface: faceSensNormal<suffix> (and with
    // writeAllSurfaceFiles faceSensVec, faceSensNormalVec) per boundary face.
    struct FaceSensFields {
        std::string prefix = "faceSensNormal";
        std::string suffix;
        std::vector<label> patches;
        std::vector<scalar> normal;
        std::vector<Vec3> vec, normalVec;
    };
    std::vector<FaceSensFields> faceSensFields_;
    // v2412 sensitivityMultiple: the point fields of each surface type.
    struct PointSensFields {
        std::string suffix;
        std::vector<scalar> normal;
        std::vector<Vec3> vec, normalVec;
    };
    std::vector<PointSensFields> pointSensFields_;
    // Smooths the face sensitivities (per boundary face; the sensitivity
    // patches' entries are replaced); returns their normal components.
    std::vector<scalar> smoothSurfaceSens(const SensitivitySpec& sp, std::vector<Vec3>& faceSens);
    std::vector<Vec3> v2412PointToFaceSens(const SensitivitySpec& sp, const std::vector<Vec3>& pointSens,
                                           const std::vector<scalar>& pointMagSf) const;
    bool writeAllSurfaceFiles_ = false;
    std::vector<std::pair<std::string, std::string>> derivativeFiles_;  // path, content
    scalar operatingPointWeight_ = 1;

    // steadyOptimisation: the shape optimisation loop (shapeOptimisation
    // with a volumetricBSplines mesh movement).
    bool steadyOpt_ = false;
    // designVariables type shape, shapeType volumetricBSplines (v2412 writes
    // uniform/volumetricBSplinesDesignVariables even in sensitivity runs).
    bool volBSplinesDesignVars_ = false;
    // v2412 Bezier displacement by laplacianMotionSolver: its (zero)
    // pointMotionU/cellMotionU are written with every time.
    bool laplacianMotionFields_ = false;
    label primalInitialIters_ = 0, adjointInitialIters_ = 0;
    long long cycleStartIndex_ = 0;  // time index before the first cycle
    bool writeEachMesh_ = false, updateGeometry_ = true;
    std::string updateMethod_;  // steepestDescent, conjugateGradient, BFGS, DBFGS, LBFGS or SR1
    scalar eta_ = 1;            // updateMethod step
    bool etaSet_ = false;       // eta given or computed
    bool maxDispSet_ = false;   // meshMovement maxAllowedDisplacement given
    scalar maxAllowedDisplacement_ = 0;
    std::vector<label> optPatches_;      // the sensitivities' patches (mesh movement)
    std::vector<scalar> objectiveSens_;  // aggregated sensitivities, 3 per control point
    std::vector<scalar> correction_, cumulativeCorrection_;
    // Quasi-Newton and conjugate-gradient state (OpenFOAM updateMethod
    // subclasses). bfgsCounter_ is the method's counter; hessianInv_ holds
    // the inverse Hessian (BFGS, SR1) or the Hessian (DBFGS).
    scalar etaHessian_ = 1, curvatureThreshold_ = 1e-10;
    scalar dampingGamma_ = 0.2;     // DBFGS gamma
    scalar ratioThreshold_ = 1e-8;  // SR1
    label nSteepestDescent_ = 1, bfgsCounter_ = 0, nPrevSteps_ = 10;
    bool scaleFirstHessian_ = false;
    std::string betaType_ = "FletcherReeves";  // conjugateGradient
    std::vector<label> activeDesignVars_;
    std::vector<scalar> hessianInv_, hessianInvOld_;  // dense, row major
    std::vector<scalar> derivativesOld_, correctionOld_;
    std::vector<scalar> dxOld_, sOld_;               // conjugateGradient (active variables)
    std::vector<std::vector<scalar>> lbfgsY_, lbfgsS_;  // LBFGS history (active variables)
    // Constrained methods: SQP (damped BFGS Hessian of the Lagrangian in
    // hessianInv_, dumpingThreshold in dampingGamma_) and constraintProjection.
    std::vector<std::vector<scalar>> constraintSensOld_;
    std::vector<scalar> lamdas_;
    // v2412 updateMethod ISQP for shape designs (adjoint_shape_isqp.cpp);
    // its coefficients (updateMethod::coeffsDict) and the design
    // variables' bounds (volumetricBSplinesDesignVariables).
    std::shared_ptr<Isqp> isqp_;
    const io::Dictionary* isqpCoeffs_ = nullptr;
    struct ShapeBoundSpec {
        bool hasList = false, hasScalar = false, hasCP = false;
        std::vector<scalar> list;
        scalar value = 0;
        Vec3 cp{};
    } boundSpec_[2];  // lower, upper
    bool nonOverlappingCPs_ = false, updateBounds_ = true, boundsRead_ = false, boundsInit_ = false;
    std::vector<scalar> dvLower_, dvUpper_;  // empty: no bound
    // v2412 optimisation/convergence (designVariablesUpdate::checkConvergence).
    struct {
        bool designVariables = false, objective = false;
        scalar designVariablesTol = 0, objectiveTol = 0, feasibilityTol = 1e-6;
    } convergence_;
    bool objectiveOldSet_ = false, optimisationConverged_ = false;
    scalar objectiveOld_ = 0;
    bool checkConvergenceV2412(const std::vector<scalar>& correction);
    scalar mu_ = 0, sqpDelta_ = 0.1, objectiveValue_ = 0;
    bool useCorrection_ = true, meritFileStarted_ = false;
    // Line search (ArmijoConditions with a bisection or quadratic step
    // update); empty type = fixed step.
    std::string lineSearchType_, stepUpdateType_;
    scalar initialStep_ = 1, minStep_ = 0.3, c1_ = 1e-4, stepRatio_ = 0.7, step_ = 0, prevMeritDeriv_ = 0;
    label lineSearchMaxIters_ = 4, lineSearchIter_ = 0;
    bool extrapolateInitialStep_ = false;

    io::FieldData Uadata_, padata_, madata_;
    std::unique_ptr<fv::volVectorField> Ua_, ma_;
    std::unique_ptr<fv::volScalarField> pa_;
    std::unique_ptr<fv::surfaceScalarField> phia_;
    // The fields themselves (the unique_ptrs swap during adjoint iterations).
    const fv::volVectorField* Up_ = nullptr;
    const fv::volScalarField* pp_ = nullptr;
    const fv::surfaceScalarField* phip_ = nullptr;
    const fv::volVectorField* Uap_ = nullptr;
    const fv::volScalarField* pap_ = nullptr;
    const fv::surfaceScalarField* phiap_ = nullptr;
    Array<scalar> paPrevIter_, paPrevIterBoundary_;
    scalar adjointContErr_ = 0;
    bool adjointPhase_ = false;
    // Adjoint turbulence.
    std::unique_ptr<AdjointSA> sa_;
    const models::SpalartAllmaras* primalSA_ = nullptr;
    io::FieldData nuaData_;
    std::unique_ptr<fv::volScalarField> nuaTilda_;
    std::unique_ptr<AdjointSST> sst_;
    models::KOmegaSST* primalSST_ = nullptr;
    io::FieldData kaData_, waData_;
    std::unique_ptr<fv::volScalarField> ka_, wa_;
    std::vector<Vec3> adjMomentumBCSource_;  // per boundary face
    // Adjoint eikonal equation (distance sensitivities).
    bool includeDistance_ = false;
    label eikonalIters_ = 1000;
    scalar eikonalTolerance_ = 1e-6, eikonalEpsilon_ = 0.1;
    std::unique_ptr<fv::volScalarField> da_;
    bool daCreated_ = false, daWritten_ = false;
    io::FieldData daData_;
    bool maCreated_ = false;
    bool maWritten_ = false;
    std::string objectiveDir_;
    mutable bool objectiveFileStarted_ = false;
    // Several adjoint solvers per manager: the members above hold the
    // active one; the others wait in adjointStates_ (swapped in and out).
    struct AdjointState {
        std::string name, fieldSuffix;
        bool isConstraint = false, isDoubleSided = false, isNull = false, inactive = false, noSens = false;
        label iters = 0, initialIters = 0;
        const io::Dictionary* residualControl = nullptr;
        const io::Dictionary* controls = nullptr;
        std::vector<Objective> objectives;
        std::string atcModel;
        Array<scalar> atcLimiter;
        io::FieldData Uadata, padata, madata;
        std::unique_ptr<fv::volVectorField> Ua, ma;
        std::unique_ptr<fv::volScalarField> pa;
        std::unique_ptr<fv::surfaceScalarField> phia;
        Array<scalar> paPrevIter, paPrevIterBoundary;
        scalar contErr = 0;
        bool maCreated = false, maWritten = false, fileStarted = false;
        std::vector<scalar> sens;  // aggregated control-point sensitivities
        // The solver's adjoint manager: its primal solver and weight.
        label primal = 0;
        scalar opWeight = 1;
        // Adjoint Spalart-Allmaras and eikonal state.
        std::unique_ptr<AdjointSA> sa;
        io::FieldData nuaData, daData;
        std::unique_ptr<fv::volScalarField> nuaTilda, da;
        std::unique_ptr<AdjointSST> sst;
        io::FieldData kaData, waData;
        std::unique_ptr<fv::volScalarField> ka, wa;
        std::vector<Vec3> adjMomentumBCSource;
        bool daCreated = false, daWritten = false;
    };
    std::vector<AdjointState> adjointStates_;
    label activeAdjoint_ = 0;
    std::vector<scalar> solverSens_;  // the active solver's control-point sensitivities
    std::vector<std::vector<scalar>> constraintSens_;  // aggregated, one per constraint solver
    std::vector<scalar> constraintValues_;
    void aggregateSensitivities();
    std::string fieldSuffix_;    // the active solver's field suffix (useSolverNameForFields)
    bool isConstraint_ = false;  // the active solver is a constraint
    bool isDoubleSided_ = false;  // ... a v2412 double-sided constraint (isConstraint_ false)
    bool isNullAdjoint_ = false;  // the active solver is a v2412 adjointNull
    // v2412 `active false`: fields and objectives exist, the equations are
    // never solved; `computeSensitivities false`: no sensitivities.
    bool adjointInactive_ = false, noSensitivities_ = false;
    void swapAdjointState(AdjointState& s);
    void activateAdjoint(label i);
    label nAdjointSolvers() const { return static_cast<label>(adjointStates_.size()); }
    label adjointPrimal_ = 0;  // the active adjoint solver's primal solver

    // Several primal solvers (operating points): the base solver's U, p,
    // phi and momentum transport model hold the active one, the others wait
    // in primalStates_ (swapped in and out). Empty with one primal solver
    // without useSolverNameForFields (the base fields as they are).
    struct PrimalState {
        std::string name, suffix;
        label iters = 0, initialIters = 0;
        const io::Dictionary* residualControl = nullptr;
        const io::Dictionary* controls = nullptr;
        io::FieldData Udata, pdata;
        std::unique_ptr<fv::volVectorField> U;
        std::unique_ptr<fv::volScalarField> p;
        std::unique_ptr<fv::surfaceScalarField> phi;
        std::unique_ptr<models::IncompressibleMomentumTransport> turbulence;
        Array<scalar> pPrevIter, pPrevIterBoundary;
        scalar contErr = 0;
        std::string momentumPhiName;
    };
    std::vector<PrimalState> primalStates_;
    label activePrimal_ = 0;
    std::string primalSuffix_;  // the active primal solver's field suffix
    void swapPrimalState(PrimalState& s);
    void activatePrimal(label i);
    label nPrimalSolvers() const { return primalStates_.empty() ? 1 : static_cast<label>(primalStates_.size()); }
    // Builds the primal solvers' renamed fields and models (useSolverNameForFields).
    void setupPrimalSolvers(const std::vector<std::string>& names, const std::vector<std::string>& suffixes);

    static bool translateV2412OptimisationDict(io::Dictionary& d);
    bool v2412Layout_ = false;
    void readOptimisationDict();
    void readOptimisationLoop();
    // The primal (adjoint false) or adjoint solve of one optimisation cycle:
    // SIMPLEControlOpt sub-cycles the cycle's time step into nIters
    // iterations.
    void subCycledSolve(bool adjoint);
    void primalObjectives();
    int runOptimisation();
    // updateMethod::returnCorrection.
    std::vector<scalar> computeCorrection();
    // The design update of an optimisation cycle (steadyOptimisation::
    // fixedStepUpdate without its primal solve).
    void updateDesign();
    void computeEta(std::vector<scalar>& direction);
    void applyCorrection(const std::vector<scalar>& direction);
    void writeUpdate(const std::vector<scalar>& direction);
    scalar meritFunction();
    scalar objectiveAndConstraintValues();  // prints, sets objectiveValue_ and constraintValues_
    std::vector<scalar> sqpCorrection();
    void writeMeritFunction(double cycle = -1);  // cycle: the row label (default time - 1)
    void lineSearchUpdate(std::vector<scalar>& direction);
    void readShapeBounds(const io::Dictionary& meshMovement);
    void initShapeBounds();
    void updateShapeBounds();
    std::vector<scalar> shapeDesignVariables() const;
    std::vector<scalar> shapeIsqpCorrection();
    void ensureShapeIsqp();
    void writeShapeBounds(std::string& designVariablesFile, const io::WriteOptions& o) const;
    // Bounded control-point movement of a correction (one entry per control
    // point of all boxes).
    std::vector<Vec3> controlPointMovement(const std::vector<scalar>& correction) const;
    void moveMesh(const std::vector<Vec3>& cpMovement);
    void writeControlPoints(const adjoint::VolBSplinesBox& box, const std::string& timeName,
                            bool initial = false) const;
    // Primal field averaging (solutionControls/averaging, v1912
    // incompressibleVars/RASModelVariables mean fields): running means of
    // U, p, phi and the turbulence fields, used by the objective
    // derivatives, the adjoint and the sensitivities (swapped into the
    // primal fields while those run) and written as <name>Mean.
    struct MeanFields {
        bool average = false;
        label startIter = -1, averageIter = 0, iter = 0;
        std::vector<Vec3> U, Ust;
        std::vector<scalar> p, pst, phi, phist, nuTilda, nuTildast, nut, nutst;
        bool swapped = false;
    } mean_;
    std::vector<io::FieldData> meanWriteData_;
    void resetMean();
    void accumulateMean();
    void swapMean(bool toMean);
    void writeAll();
    void meanObjectives();
    void warnEarlyConvergence(label iter);
    std::vector<scalar> computeAtcLimiter(const io::Dictionary& atc, std::vector<scalar>* boundary);
    bool useMean() const { return mean_.average && mean_.averageIter > 0; }
    // The name of a primal field as v1912 sees it: the mean fields are
    // named <name>Mean, and scheme names (div(-phiMean,Ua), grad(UMean))
    // follow the field names.
    std::string primalName(const std::string& n) const { return mean_.swapped ? n + "Mean" : n; }
    // negate: the left side of a double-sided constraint, targetLeft - J.
    scalar JCycle(const Objective& o, bool negate = false) const {
        scalar j = mean_.average ? o.JMean : o.J;
        if (o.hasTarget) j = negate ? -j + o.targetLeft : j - o.target;
        return o.hasNormFactor ? j / o.normFactor : j;
    }
    void readAdjointFields();
    // The constraint values: one per single-sided constraint solver, then
    // two per double-sided one (adjointSolverManager::nConstraints).
    label nConstraintValues() const;
    bool criteriaSatisfied(const io::Dictionary* rc) const;
    void computeObjectives(bool updateDerivatives);
    void normaliseObjectives();
    void topOVolumeObjective(Objective& o, bool updateDerivatives);
    // Topology optimisation (v2412 designVariables type topO, adjoint_topology.cpp).
    struct TopO;
    std::unique_ptr<TopO> topO_;
    void readTopO(const io::Dictionary& designVariables);
    void topOUpdate(const std::vector<scalar>& correction);
    void topORegularise(const std::vector<scalar>& source, std::vector<scalar>& result, bool isTopoField,
                        scalar minSetValue = 0, bool fixValues = true);
    void readLevelSet(const io::Dictionary& designVariables);
    void levelSetUpdate(const std::vector<scalar>& correction, bool initial = false);
    void topOSensitivities();
    void topOUpdateDesign();
    std::vector<scalar> nullSpaceCorrection();
    void writeTopOUniform() const;
    void readTopOLoop(const io::Dictionary& opt);
    void writeTopOFields(std::vector<io::FieldData>& data) const;
    // An origin of the level-set distance wave: a mesh face, the point it
    // starts from and its squared distance from it.
    struct TopOSeed {
        label face;
        Vec3 origin;
        scalar distSqr;
    };
    void writeTopOIsoSurface(std::vector<TopOSeed>* seeds = nullptr) const;
    // FaceCellWave of wallPointData from the seeds: each cell's squared
    // distance to its nearest seed origin (negative when unreached).
    std::vector<scalar> topOSeedWave(const std::vector<TopOSeed>& seeds) const;
    scalar partialVolumePatchSum(label patchi) const;
    void allAdjointObjectives(double t);
    void forceObjective(Objective& o, const std::vector<Tensor>& devReff, bool updateDerivatives);
    void writeObjectiveInstant(double t) const;
    void writeObjectiveFile(double t) const;
    void writeObjectiveFileV2412(double t) const;
    // solverDictsOnly: only the adjoint solvers' dictionaries (v2412
    // adjointSolverManager forcing the solver's own write).
    void writeUniformV2412(bool solverDictsOnly = false) const;
    void markNoSensitivities(label k);
    void writeShapeUniformV2412() const;
    bool meshMoved_ = false;
    void writeCpuCostRow(label lineSearchIters, bool header);
    void tagAdjointSolverName(io::FieldData& fd) const;
    label cpuCostPrimalTotal_ = 0, cpuCostAdjointTotal_ = 0;
    scalar cpuCostLast_ = 0;
    void writeInstantSeparatorV2412(label primal) const;
    std::vector<label> primalAverageIter_;
    std::vector<std::vector<scalar>> v2412Derivatives_;  // per adjoint solver (sensitivitySurfacePoints)
    std::vector<char> v2412DerivativesSet_;
    fv::fvVectorMatrix adjointMomentum();
    void computeSensitivities();
    int runSensitivitiesOnly();
    void writeObjectiveMeanValues() const;
    static inline bool sensitivitiesOnly_ = false;
    void readSensitivitySpec(const io::Dictionary& d, const std::string& name,
                             const std::vector<std::string>& parentPatches, SensitivitySpec& s);
    void readVolBSplines();
    void applyRestartPoints();
    void readRestartState();
    void readRestartStateV1912();
    void restartSensitivitiesV1912();
    bool restartSensitivitiesPending_ = false;
    bool restartOpt_ = false, restartPointsApplied_ = false;
    void readBezier();
    // Control-point sensitivities of a parameterised type into
    // derivativeFiles_ (written as the given base names).
    std::string volBSplinesDerivativeFile(const std::vector<std::vector<Vec3>>& columns,
                                          const std::vector<std::string>& names) const;
    // Adjoint Spalart-Allmaras (adjoint_turbulence.cpp).
    void saRead(const io::Dictionary& adjointRASProperties);
    void saReadFields();
    std::vector<scalar> saNuTilda() const;  // primal nuTilda, cells then boundary
    std::vector<scalar> saY() const;        // wall distance, cells then boundary
    void saUpdatePrimalRelatedFields();
    Array<Vec3> saMeanFlowSource();
    // True when the primal nut uses nutUSpaldingWallFunction on the patch.
    bool isSpaldingPatch(label patchi) const;
    void saWallFunctionMomentumSource(fv::fvVectorMatrix& M) const;
    void saCorrect();
    std::vector<Tensor> saFISensitivityTerm() const;
    // Adjoint k-omega SST (adjoint_komega_sst.cpp).
    void sstRead(const io::Dictionary& adjointRASProperties);
    void sstReadFields();
    void sstUpdatePrimalRelatedFields();
    Array<Vec3> sstMeanFlowSource();
    void sstCorrect();
    std::vector<Tensor> sstFISensitivityTerm() const;
    std::vector<scalar> sstDNutdbMultU(const std::vector<Vec3>& Ua) const;
    std::vector<scalar> sstDNutdbMult(const fv::volScalarField& primal, const std::vector<scalar>& adjoint,
                                      const std::vector<scalar>& coeff) const;
    std::vector<scalar> sstCoeffsDifferentiation(const fv::volScalarField& primal, const std::vector<scalar>& adjoint,
                                                 const std::vector<int>& bc) const;
    std::vector<scalar> sstDRdnut() const;
    std::vector<scalar> sstDRdF1() const;
    std::vector<scalar> sstF1Source(int var) const;
    std::vector<scalar> sstCDkOmegaSource(int var) const;
    std::vector<scalar> saDistanceSensitivities() const;
    std::vector<Vec3> saWallShapeSensitivities() const;
    // The adjoint eikonal equation: solves for da with the source; the
    // distance sensitivities of the faces and the volume term entering the
    // adjoint mesh movement.
    void solveAdjointEikonal(const std::vector<scalar>& source);
    std::vector<Vec3> eikonalDistanceSensitivities() const;
    std::vector<Tensor> eikonalFISensitivityTerm() const;
};

}  // namespace vela::solvers
