// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <typeinfo>

// Incompressible pressure-velocity solvers reading OpenFOAM cases:
//   SimpleSolver  steady SIMPLE / SIMPLEC   (simpleFoam equivalent)
//   PimpleSolver  transient PISO / PIMPLE   (pimpleFoam equivalent)
// Both use Rhie-Chow interpolation through the HbyA flux, as OpenFOAM.
// All field data stays on the device; only scalar residuals and diagnostics
// are copied to the host inside the iteration loop.

#include <chrono>
#include <functional>
#include <iosfwd>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "vela/functionObjects/population_balance_view.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/ncc_remap.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::parallel {
struct DecomposedNcc;
}  // namespace vela::parallel

namespace vela::functionObjects {
class FunctionObjectList;
class PatchForces;
class Host;
struct HydrostaticPressureRequest;
}  // namespace vela::functionObjects

namespace vela::lagrangian {
class KinematicCloud;
}  // namespace vela::lagrangian

namespace vela::thermo {
class FluidThermo;
class Chemistry;
}  // namespace vela::thermo

namespace vela::lagrangian {
struct ImplicitPackingData;
}

namespace vela::solvers {

class LaplacianMotion;
struct MotionSolveServices;
class InterfaceTracking;
class BodyMotion;
struct MeshRefinement;

// OpenFOAM's Time: current time, step and write control.
class RunTime {
public:
    // userScale: user time units per second (crank-angle engine time). The
    // controlDict times (startTime as the directory value, endTime, deltaT,
    // writeInterval of runTime writes, maxDeltaT) are then in user time and
    // converted; value() is in seconds, timeName() in user time.
    RunTime(const io::ControlDict& control, double startTime, long long startIndex = 0, double userScale = 1);
    // OpenFOAM 13/14 Time::beginTime (controlDict, else the start time's
    // uniform/time, else the start time, in user time): runTime writes count
    // from it, so a restart keeps the first run's write schedule.
    void setBeginTime(double userBegin);
    double beginTime() const { return begin_ * userScale_; }
    // A restart with adjustTimeStep: the time step and the previous one, as
    // written in <time>/uniform/time.
    void setRestartDeltaT(double dt, double dt0) {
        dt_ = initDt_ = dt;
        dt0_ = dt0;
    }

    double value() const { return t_; }
    double deltaT() const { return dt_; }
    double deltaT0() const { return dt0_; }
    // OpenFOAM's Time::deltaT0() as written in uniform/time: the previous
    // step, and in the first step the time step the run started with
    // (controlDict's, or the restart's) before any adjustment.
    double writtenDeltaT0() const { return writtenDt0_; }
    long long timeIndex() const { return index_; }
    // The time index of the start time (<start>/uniform/time, 0 without).
    long long startTimeIndex() const { return startIndex_; }
    const std::string& timeName() const { return name_; }
    double userTimeScale() const { return userScale_; }
    // True while time + 0.5*deltaT < endTime (stopAt endTime).
    bool running() const;
    // Advance by deltaT, updating the write flag.
    void increment();
    bool writeTime() const { return writeTime_; }
    void setDeltaT(double dt, bool adjustToWrite = true);
    // Replaces every deltaT the solver sets by f(time) (setTimeStep).
    // OpenFOAM builds the function objects when the time step is first
    // adjusted (functionObjectList::adjustTimeStep reads them): if the
    // solver already adjusted the step at this index (setInitialDeltaT),
    // the function acts on it now, as it did there.
    void setDeltaTFunction(std::function<double(double)> f) {
        dtFunction_ = std::move(f);
        if (adjustIndex_ == index_ && dtFunctionIndex_ != index_) {
            dtFunctionIndex_ = index_;
            dt_ = dtFunction_(t_);
        }
    }
    // OpenFOAM 13's setTimeStep function object (adjustTimeStep off): its
    // execute, at the start of every step but the first, sets deltaT =
    // f(time) (write-adjusted) before the time advances.
    void setStepStartDeltaTFunction(std::function<double(double)> f) { stepStartDt_ = std::move(f); }
    // OpenFOAM 13's functionObjectList::timeToNextAction (a function
    // object's next action, such as the meshToMesh topology changer's next
    // mesh): with adjustableRunTime the step lands on it as on a write time.
    void setNextActionFunction(std::function<double(double)> f) { nextAction_ = std::move(f); }
    // The function objects' part of it (adjustableRunTime execute and write
    // controls): the time to the next of their actions.
    void setFunctionObjectsNextAction(std::function<double()> f) { foNextAction_ = std::move(f); }
    // functionObject::adjustTimeStep that only shortens the step (v2412
    // setTimeStepFaRegion): f(deltaT) is the step it asks for, applied
    // once per time index when shorter.
    void setDeltaTAdjuster(std::function<double(double)> f) { dtAdjuster_ = std::move(f); }
    // Force a write at the current time (writeNow / converged).
    void forceWrite() { writeTime_ = true; }
    // Jump to an existing time (post-processing).
    // The index is the one in <time>/uniform/time (index >= 0), as
    // OpenFOAM's -postProcess; one more than before without it.
    void setTime(double t, const std::string& name, long long index = -1) {
        t_ = t;
        name_ = name;
        index_ = index >= 0 ? index : index_ + 1;
    }
    double endTime() const { return control_.endTime; }
    // Moves the end time (adjointOptimisationFoam's solver controls).
    void setEndTime(double t) { control_.endTime = t; }
    const io::ControlDict& control() const { return control_; }

private:
    void adjustDeltaTForWrite();

    io::ControlDict control_;
    double userScale_ = 1;
    int basePrecision_ = 6;  // controlDict timePrecision (OpenFOAM 13's tolerance)
    double start_, t_, dt_, dt0_, lastDt_ = 0;
    double begin_ = 0;  // write-schedule origin (start_ unless setBeginTime)
    double initDt_ = 0, writtenDt0_ = 0;
    long long index_, startIndex_;
    long long writeTimeIndex_ = 0;
    bool writeTime_ = false;
    std::string name_;
    std::function<double(double)> dtFunction_;
    std::function<double(double)> stepStartDt_;
    std::function<double(double)> nextAction_;
    std::function<double()> foNextAction_;
    long long dtFunctionIndex_ = -1;  // the time index setTimeStep last acted at
    std::function<double(double)> dtAdjuster_;
    long long dtAdjusterIndex_ = -1;  // the time index the adjuster last cut the step at
    long long adjustIndex_ = -1;      // the time index of the last adjusting setDeltaT
};

// What a solver rebuilt on a refined mesh takes over from the solver it
// replaces (IncompressibleSolver::takeResumeState / resume).
// dynamicMotionSolverTopoFvMesh: the mesh modifiers and the motion
// solver's initial points, kept across rebuilds (layer_topology.cpp).
struct LayerTopology;
struct MeshToMeshChanger;
struct MeshToMeshMapping;
// dynamicMotionSolverFvMeshAMI: the original mesh and the motion's
// reference points, kept across rebuilds (mesh_refinement.cpp).
struct AmiTopology;

struct ResumeState {
    ResumeState();
    ~ResumeState();  // the function-object types are complete there
    std::unique_ptr<RunTime> time;
    std::shared_ptr<MeshRefinement> refinement;
    std::shared_ptr<LayerTopology> layers;
    std::shared_ptr<MeshToMeshChanger> meshToMesh;
    std::shared_ptr<AmiTopology> amiTopology;
    std::shared_ptr<const io::CaseOverlay> overlay;
    long long nIterations = 0;
    scalar cumulativeContErr = 0;
    bool unreadScanned = false;
    double setupSeconds = 0, writeSeconds = 0, cpu0 = 0;
    std::chrono::steady_clock::time_point start, loopStart, lastMark;
    // The function objects carried over (released from the old mesh), with
    // their fields mapped to the new one.
    std::unique_ptr<functionObjects::Host> foHost;
    std::unique_ptr<functionObjects::FunctionObjectList> functionObjects;
    std::vector<io::FieldData> foFields;
    // Old-time levels the replaced solver had created: OpenFOAM keeps (and
    // maps) them, so the rebuilt solver must not create them lazily again.
    std::vector<std::string> oldTimeLevels;
    // OpenFOAM 13 couples between regions across a meshToMesh swap
    // (fvMeshStitcher conforms the fields before it, the patches are mapped,
    // the new mesh's stitch unconforms them): a nonConformalMappedWall
    // patch's value or coefficient, the area-weighted mean over each
    // original face's coupled parts, mapped onto the new mesh's original
    // faces.
    struct MappedWallValues {
        std::string field, patch, entry;
        int nComponents = 1;
        std::vector<double> values;  // per original face of the new mesh
        std::vector<char> mapped;    // whether it had coupled faces before
    };
    std::vector<MappedWallValues> mappedWalls;
    // Crank-Nicolson counters of the replaced solver (its ddt0 values travel
    // mapped in the snapshot): OpenFOAM maps the DDt0Fields and keeps their
    // time indices, so the rebuilt solver continues rather than restarts.
    struct CnCounters {
        scalar coef = 1, offCentre = 0;
        long long index = -1, steps = 0, evaluated = -1;
        bool evaluatedOnce = false, restarted = false;
    };
    std::map<std::string, CnCounters> cnFields;
    // fvOption state (meanVelocityForce gradient), by option name.
    std::map<std::string, std::vector<double>> optionStates;
    bool cnCorrCarried = false;
    long long cnCorrIndex = -1, cnCorrSteps = 0, cnCorrFirstAdvance = -1, cnCorrEvaluated = -1;
    bool cnCorrRestarted = false;
    // Solver state that is not a field (saveSolverState/restoreSolverState).
    std::vector<double> solverState;
};

// Options of the pressure corrector shared by SIMPLE and PIMPLE.
struct PressureCorrectorOptions {
    // Called once the corrector has read all it needs from UEqn (A, H, H1),
    // before the pressure solve; UEqn must not be used after it.
    std::function<void()> releaseUEqn;
    bool consistent = false;  // SIMPLEC
    bool transient = false;   // pimpleFoam form (ddtCorr, rAtU limiter)
    label nNonOrthCorr = 0;
    bool finalOuter = true;      // last outer (PIMPLE) iteration
    bool finalCorrector = true;  // last PISO corrector of the outer iteration
    // v2412 transient solverInfo residual fields: first outer iteration and
    // first PISO corrector (pimpleControl's firstIteration flag).
    bool firstIterFlag = false;
    // p_rgh corrector: adjustPhi when the pressure has no fixed level
    // (interFoam and buoyantBoussinesqSimpleFoam do, buoyantBoussinesqPimpleFoam
    // does not).
    bool adjustPhi = true;
    // porousSimpleFoam's pressure-implicit porosity: trTU = inv(I*A + the
    // zones' resistance) replaces rAU in HbyA, the pressure laplacian
    // (scheme laplacian(rAU,p)) and the momentum corrector.
    const fv::VolField<SymmTensor>* trTU = nullptr;
    // porousSimpleFoam: its rAU (or trTU) is named "rAU" (scheme
    // laplacian(rAU,p)).
    bool porous = false;
    // reactingParcelFoam's p_rgh corrector (CompressibleSolver::
    // correctPressurePRgh): the parcels' mass source Srho (per cell, null:
    // none) on the right-hand side, no reference level, and the pressure
    // limits applied after the continuity equation.
    bool parcelPRgh = false;
    // SIMPLErho of the solvers that read it: rhoPimpleFoam's family,
    // reactingParcelFoam, and OpenFOAM 13 and 14 everywhere.
    bool simpleRho = false;
    const scalar* Srho = nullptr;
    // ... and fvOptions(psi, p_rgh, rho.name()) (scalarSemiImplicitSource).
    bool rhoOptions = false;
    // OpenFOAM 13 massSource fvModels: each cell's mass rate (kg/s, not
    // divided by the volume), added with Srho (null: none).
    const scalar* Smass = nullptr;
    // OpenFOAM 13 clouds with `rho semiImplicit`: Srho enters as
    // Sp(neg(S) S/p, p) + pos0(S) S (implicit only where mass leaves).
    bool SrhoSemi13 = false;
    // rhoReactingBuoyantFoam's p_rgh corrector: no reference level, and
    // correctRho, dpdt and the continuity equation after the solution.
    bool reactingBuoyant = false;
    // sprayFoam's pEqn.H (with the legacy reactingFoam corrector): rho =
    // thermo.rho() clipped to rhoMin / rhoMax and relaxed before and after
    // the pressure solution, Srho added after the laplacian, no pressure
    // limits, and the "rho min/max" log line.
    bool sprayP = false;
    // coalChemistryFoam's pEqn.H: sprayFoam's without the density clipping
    // and relaxation, the trailing p.relax and the "rho min/max" line.
    bool coalP = false;
    // simpleReactingParcelFoam's pEqn.H (steady): psip0, Srho after the
    // laplacian, no flux adjustment or reference level, then p.relax,
    // thermo.correctRho(psi*p - psip0) (unclipped), continuity errors, U,
    // rho = thermo.rho() clipped to rhoMin / rhoMax and relaxed, and the
    // "p min/max" log line.
    bool simpleParcel = false;
    // OpenFOAM 13 isothermalFluid::correctPressure with steadyState ddt:
    // the steady corrector starting from the relaxed thermodynamic density.
    bool foundationSteady = false;
    // simpleCoalParcelFoam's pEqn.H: simpleParcel's with thermo.rho() -=
    // psi*p before and += psi*p after the solution instead of correctRho.
    bool simpleCoal = false;
};

// Whether the relaxation of p, p_rgh and rho in a pressure corrector takes
// the factor of "<name>Final". v1912 to v2606: in the last outer iteration
// of a transient run. OpenFOAM 13/14 (pisoControl::isFinal): in the last
// corrector of every outer iteration, steady runs included; for an equation
// inside the non-orthogonal loop, in its last pass only.
inline bool relaxFinal(const PressureCorrectorOptions& o, bool finalNonOrth = true) {
    return io::foundationCompressibleForms() ? o.finalCorrector && finalNonOrth : o.transient && o.finalOuter;
}

// Validation only: VELA_EMULATE_V1912_ALIASING=1 reproduces a defect of the
// Debian OpenFOAM v1912 build, whose `tmp<tensorField> & tmp<vectorField>`
// writes the result into the vector's storage and, in every odd cell, reads
// the already-updated x (and y) components back (see docs/solvers.md).
bool emulateV1912Aliasing();

// T & v; with `aliased`, as that defective product computes it.
VELA_HD inline Vec3 tensorDotV1912(const SymmTensor& t, const Vec3& v, bool aliased) {
    const scalar x = t.xx * v.x + t.xy * v.y + t.xz * v.z;
    if (aliased) {
        const scalar y = t.xy * x + t.yy * v.y + t.yz * v.z;
        return Vec3{x, y, t.xz * x + t.yz * y + t.zz * v.z};
    }
    return Vec3{x, t.xy * v.x + t.yy * v.y + t.yz * v.z, t.xz * v.x + t.yz * v.y + t.zz * v.z};
}

// The fluxes of a p_rgh corrector before the pressure solve: rAU = 1/A,
// rAUf, HbyA = constrainHbyA(rAU H), phig = rAUf faceForce |Sf| and
// phiHbyA = flux(HbyA) + ddtCorr + phig (fixedFluxPressure gradients set).
struct PRghFluxes {
    std::unique_ptr<fv::volScalarField> rAU;
    std::unique_ptr<fv::surfaceScalarField> rAUf;
    std::unique_ptr<fv::volVectorField> HbyA;
    std::unique_ptr<fv::surfaceScalarField> phiHbyA, phig;
};

// Crank-Nicolson state of one ddt term (OpenFOAM's DDt0Field "ddt0(...)"):
// the off-centred time derivative on cells and boundary faces (or on faces
// for a flux), and the time index of the step that created it.
template <class T>
struct CnDdt0 {
    Array<T> c, b;
    long long start = -1;
    // OpenFOAM's timeIndex() of the DDt0Field: ddt0 is advanced at every
    // use in a step other than this one (the creation step; the run's start
    // step for a field read on a restart, whose start is -2).
    long long index = -1;
    // OpenFOAM v2412 also stamps the DDt0Field with the time index when it
    // evaluates it, so ddt0 advances once per step, at its first use; this
    // is the step of that evaluation (v2412, OpenFOAM 13 and 14 cases).
    mutable long long evaluated = -1;
};
// An old-old time level kept outside a VolField: OpenFOAM creates it as a
// copy of the old level when a ddt scheme first asks for it, and shifts it
// at every new time step from then on.
template <class T>
struct OldOld {
    Array<T> v;
    bool has = false;
    // OpenFOAM writes <field>_0 once a time step stored the old levels while
    // this one existed (and always for a <field>_0 read on a restart).
    bool writeOld = false;
    // A restart's <field>_0: the old-old level from the first step on.
    Array<T> pending;
    // oldTime().oldTime(): the level, created from `old` at the first call.
    const T* use(const Array<T>& old) {
        if (!has) {
            v = old.clone();
            has = true;
        }
        return v.data();
    }
    // At a new time step, before the old level is overwritten.
    void shift(const Array<T>& previousOld) {
        if (!pending.empty()) {
            v = std::move(pending);
            pending = Array<T>();
            has = writeOld = true;
        } else if (has) {
            v = previousOld.clone();
            writeOld = true;
        }
    }
};
// Coefficients of one Crank-Nicolson term in the current step:
//   ddt(x) = rDtCoef*(x - x0) - oc*ddt0, with ddt0 first advanced (when
//   evaluate) to rDtCoef0*(x0 - x00) - oc*ddt0.
struct CnStep {
    scalar rDtCoef = 0, rDtCoef0 = 0, oc = 0;
    bool evaluate = false;
    // Moving mesh: the old and old-old cell volumes (null on a static mesh).
    const scalar* V0 = nullptr;
    const scalar* V00 = nullptr;
};

// OpenFOAM 13 fvMeshStitcher: the volume fields' values and condition
// state on the faces of moving couples between regions
// (nonConformalMappedWall), mapped from the stitch `before` to `after`.
// `more`: fields the context's registry does not hold.
void remapNonConformalMappedPatchFields(const fv::FvContext& ctx, const NonConformalStitchLayout& before,
                                        const NonConformalStitchLayout& after,
                                        const std::vector<fv::volScalarField*>& more = {});

// OpenFOAM 13 controlDict `userTime { type engine; omega|rpm ..; }`: user
// time units (crank-angle degrees) per second, 1 for real time; registers
// the CAD unit.
double foundationUserTimeScale(const io::ControlDict& control);

class PimpleResidualControl;

class IncompressibleSolver {
public:
    IncompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm);
    virtual ~IncompressibleSolver();

    // Runs the time / iteration loop to the end. Returns 0 on success.
    // MPPIC clouds (DPMFoam, MPPICInterFoam): the finite-volume part of the
    // implicit packing model (PackingModels::Implicit), with the carrier
    // density rhoc. Public for nvcc device lambdas.
    void mppicImplicitPacking(lagrangian::ImplicitPackingData& d, const fv::volScalarField& rhoc,
                              const std::string& cloudName);
    virtual int run() = 0;
    // Frees what only the set-up needed before the time loop starts: the
    // mesh's host copy of its geometry (FvMesh::releaseHostGeometry).
    void releaseSetupMemory();

    // Public only because it holds extended __device__ lambdas (nvcc
    // refuses those in private or protected member functions).
    Array<scalar> ddtCorrBoundaryMask() const;
    // Runs the controlDict function objects on the fields of each of the
    // given time directories (the first is the start time the solver was
    // built at), as write times, without solving (OpenFOAM's -postProcess).
    int postProcess(const std::vector<std::string>& times);
    // The index in <time>/uniform/time (-1 without one).
    long long uniformTimeIndex(const std::string& timeName) const;

    // Access for tests.
    const fv::volVectorField& U() const { return *U_; }
    // Multi-region coupling: the velocity field (its conditions) and its file data.
    fv::volVectorField& velocityField() { return *U_; }
    const io::FieldData& velocityData() const { return Udata_; }
    const PolyMesh& polyMeshRef() const { return *polyMesh_; }
    const fv::volScalarField& p() const { return *p_; }
    const fv::surfaceScalarField& phi() const { return *phi_; }
    const fv::FvContext& context() const { return *ctx_; }
    const RunTime& runTime() const { return *time_; }
    bool hasRunTime() const { return time_ != nullptr; }
    const models::IncompressibleMomentumTransport& turbulence() const { return *turbulence_; }
    const fv::FvOptions& fvOptions() const { return *fvOptions_; }
    const fv::MRFZoneList& mrf() const { return *mrf_; }

    // First initial residual of each field in the last iteration
    // (vector fields: largest component), as OpenFOAM's residual control.
    const std::map<std::string, scalar>& initialResiduals() const { return residuals_; }
    // Every linear solve of the current time step by field name (vector
    // fields: one entry per solve, holding the solved components).
    const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>& solverPerformance() const {
        return solverPerf_;
    }
    // controlDict function objects (null before run() starts them).
    const functionObjects::FunctionObjectList* functionObjects() const { return functionObjects_.get(); }
    // A scalar field a function object made (scalarTransport's field), or
    // null.
    fv::volScalarField* functionObjectScalar(const std::string& name);

    // Algorithm building blocks. Public because nvcc does not allow device
    // lambdas inside private or protected member functions.

    // Momentum equation without the pressure gradient (relaxed).
    std::unique_ptr<fv::fvVectorMatrix> assembleMomentum(bool transient, bool finalIter);
    // The stress term of the momentum equation: the momentum transport's
    // divDevReff(U) (nonNewtonianIcoFoam replaces it).
    virtual fv::fvVectorMatrix momentumStress(fv::volVectorField& U);
    // Terms added to the momentum matrix after its relaxation (before the
    // fvOptions constraints): porousSimpleFoam's porosity resistance.
    virtual void addMomentumResistance(fv::fvVectorMatrix& /*UEqn*/) {}
    // After the pressure correctors, before the turbulence correction
    // (SRF solvers: U = Urel + the frame velocity).
    virtual void updateDerivedVelocity() {}
    // U keeps an old-old level (backward fvc::meshPhi(U) combines two
    // steps' mesh fluxes once it does).
    virtual bool velocityHasOldOld() const;
    // Solves UEqn == -grad(p) and records residuals.
    void solveMomentum(fv::fvVectorMatrix& UEqn, bool finalIter);
    // OpenFOAM adjustPhi: scales the adjustable outflow of phiHbyA so that
    // the boundary fluxes balance (pressure without a fixed level).
    void adjustPhi(fv::surfaceScalarField& phiHbyA);
    // One pressure correction (pEqn.H of simpleFoam / pimpleFoam).
    void correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);

    // Prints the notices recorded so far (vela/io/notices.hpp); with
    // `scanUnread`, first records the case keywords nothing has read.
    // Called after setup and after the first iteration.
    void reportNotices(bool scanUnread);

    // The p_rgh formulation of the solvers with gravity (p_rgh.cpp):
    // reads constant/g and constant/hRef; gh = g.C - ghRef and ghf.
    void readGravity();
    void makeGh(bool log = true);
    // Overset v2412: gh = (g & C) - ghRef gets one acceptor pass once the
    // stencil exists (seen on rigidBodyHull, whose hull and propeller
    // meshes are each other's donors: a second pass moves p there).
    virtual void ghAcceptorPasses(scalar* /*ghCells*/) {}
    // Radiation is not implemented: refuses a constant/radiationProperties
    // that switches a model on.
    void refuseRadiation();
    // Face force per unit area of the p_rgh equations: -ghf snGrad(rho)
    // with rho = pRghDensity() (interFoam adds surface tension).
    virtual fv::surfaceScalarField pRghFaceForce() const;
    // reconstruct((faceForce - snGrad(p_rgh)) |Sf|) at the current fields.
    fv::volVectorField pRghForce() const;
    // UEqn == reconstruct((faceForce - snGrad(p_rgh)) |Sf|), or == netForce_
    // when it is set.
    void solveMomentumPRgh(fv::fvVectorMatrix& UEqn, bool finalIter);
    // The p_rgh corrector (pEqn.H of interFoam and the Boussinesq solvers):
    // phig = rAUf faceForce |Sf|, laplacian(rAUf, p_rgh) == div(phiHbyA),
    // U = HbyA + rAU reconstruct((phig - flux)/rAUf), then p.
    void correctPRgh(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // Extra terms of the p_rgh equation (interPhaseChangeFoam's phase
    // change), added to the matrix laplacian(rAUf, p_rgh) == div(phiHbyA)
    // of each non-orthogonal corrector (the first with firstNonOrth).
    virtual void addPRghSources(fv::fvScalarMatrix& /*pEqn*/, bool /*firstNonOrth*/) {}
    // Its first part, up to the pressure equation.
    PRghFluxes pRghFluxes(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // p = p_rgh + rho gh (with the reference level), p_rgh from p.
    void updateStaticPressure(bool setReferenceLevel);
    // Value of cell `cell` of the global mesh (-1: not on this rank).
    scalar cellValue(const fv::volScalarField& f, label cell) const;
    // Logs the continuity errors of phi (continuityErrs.H), unless
    // logContinuityErrors_ is off (solvers whose pEqn.H does not include it).
    void continuityErrors();
    // The continuity errors printed after CorrectPhi (DPMDyMFoam: its own).
    virtual void correctPhiContinuityErrors() { continuityErrors(); }
    bool logContinuityErrors_ = true;

    void storeOldTimes();
    // OpenFOAM's readOldTimeIfPresent on a restart: every registered field
    // with a <name>_0 file at the start time takes it as its old level (and
    // phi phi_0), so the first backward step after a restart is the same
    // second-order step OpenFOAM takes. Called once, before the time loop.
    void readRestartOldTimes();
    // For solvers that keep old levels outside the registered fields.
    virtual void readExtraRestartOldTimes() {}
    // Whether a restart's <name>_0 is the old level of the registered field
    // `name` (a field OpenFOAM creates without reading has none).
    virtual bool readsRestartOldTime(const std::string& /*name*/) const { return true; }
    // True if a ddt term of `field` uses the backward or the Crank-Nicolson
    // scheme (OpenFOAM then keeps two old levels and writes <field>_0).
    bool ddtBackward(const std::string& field) const;
    bool ddtCrankNicolson(const std::string& field) const;
    // Crank-Nicolson: the state of term key (created zero at its first use)
    // and the coefficients of a use of ddt scheme `term` in this step.
    bool crankNicolson(const std::string& term) const;
    CnStep cnStep(const std::string& term, long long start, long long index) const;
    // The same for a kept ddt0: in v2412 cases `evaluate` is true at most
    // once per time step, and a call with `evaluates` (the caller advances
    // ddt0 when `evaluate` is true) uses it up.
    template <class T>
    CnStep cnStep(const std::string& term, const CnDdt0<T>& z, bool evaluates = true) const;
    // (a flux key, ddtCorrDdt0(phi) or ddtCorrDdt0(phi.<phase>), lives on
    // all faces).
    CnDdt0<scalar>& cnScalar(const std::string& key, label nb);
    CnDdt0<Vec3>& cnVector(const std::string& key, label nb);
    // Crank-Nicolson restart state (OpenFOAM's ddt0(<field>),
    // ddtCorrDdt0(U), ddtCorrDdt0(phi)): written with the fields and read
    // back by readRestartOldTimes.
    void appendCrankNicolsonData(std::vector<io::FieldData>& data) const;
    void readCrankNicolsonRestart();
    // The <name>_0 files of the written fields that keep two old levels.
    virtual void appendOldTimeData(std::vector<io::FieldData>& data) const;
    // Crank-Nicolson history of the pressure equation's flux correction
    // (advanced on every call from the second step, as OpenFOAM does).
    void advanceDdtCorrCrankNicolson(scalar psi, scalar dt0);
    // phiHbyA += interpolate(rAU)*ddtCorr(U, phi) for transient runs (the
    // ddt(U) scheme's form: Euler, backward or Crank-Nicolson).
    void addDdtCorr(fv::surfaceScalarField& phiHbyA, const fv::volScalarField& rAU, bool transient);
    void storePrevIter();
    virtual void courantNumber(scalar& mean, scalar& max) const;
    void writeFields();
    // Logs solver lines and records them for function objects; `record`
    // also feeds the residualControl residuals.
    void logSolve(const std::vector<linalg::SolverPerformance>& perf, bool record = true);
    // Function objects: created when the time loop starts, executed after
    // every completed time step (after the field write), ended after the
    // last one, as OpenFOAM's Time::run().
    void startFunctionObjects();
    // Registers solver fields that only the function objects look up (run
    // at the start of startFunctionObjects, after the solver's set-up).
    virtual void registerFunctionObjectFields() {}
    // The same from another dictionary's `functions` (the entries of one
    // region of a multi-region case).
    void startFunctionObjects(const io::Dictionary& controlDict);
    // After the function objects' start-time execution (OpenFOAM 13/14
    // executeAtStart), before the first time step.
    virtual void functionObjectsStarted() {}
    void executeFunctionObjects();
    // Adaptive refinement: hands the function objects (released from this
    // mesh, their fields mapped by `map`) to the rebuilt solver, which
    // takes them over on its mesh.
    void carryFunctionObjects(ResumeState& st, const std::function<void(io::FieldData&)>& map);
    void adoptFunctionObjects(ResumeState& st);
    // Each stitched face of a couple between regions takes its original
    // face's carried values (ResumeState::mappedWalls).
    void restoreMappedWallValues(const std::vector<ResumeState::MappedWallValues>& values);
    void endFunctionObjects();
    // After executeFunctionObjects(): true when a function object ended the
    // run (runTimeControl, abort). `done`: the fields were written as the
    // last ones already (converged steady run); `write` writes the fields.
    bool stopAfterFunctionObjects(bool done, const std::function<void()>& write);
    // Clears the per-time-step solver records (start of a time step).
    void clearSolverRecords();
    // OpenFOAM Foundation PIMPLE outerCorrectorResidualControl (the PIMPLE
    // dictionary's, nullptr without one): called at the start of outer
    // iterations 2, 3, ...; true when, for every controlled field solved,
    // the initial residual of its first solve in the previous iteration is
    // below `tolerance` or, relative to the first solve of the time step,
    // below `relTol`. `solveIndex` (empty at the start of the step) keeps
    // where each field's solves of the iteration begin.
    bool outerCorrectorConverged(const io::Dictionary* control, std::map<std::string, std::size_t>& solveIndex);
    // pimpleControl::loop of one time step: `while (loop.next())` runs the
    // outer iterations loop.outer = 1, 2, ... up to nOuter, or fewer once the
    // PIMPLE residualControl (OpenFOAM 13/14: outerCorrectorResidualControl)
    // is met; loop.final marks the last one. next() logs the iteration
    // (without the first one's line when logFirst is off).
    class OuterLoop {
    public:
        OuterLoop(IncompressibleSolver& solver, const io::Dictionary& pimple, label nOuter, bool logFirst = true);
        ~OuterLoop();
        bool next();
        label outer = 0;
        bool final = false;

    private:
        IncompressibleSolver& s_;
        label nOuter_;
        bool logFirst_, converged_ = false;
        std::unique_ptr<PimpleResidualControl> rc_;  // v1912 to v2606
        const io::Dictionary* control_ = nullptr;    // OpenFOAM 13/14
        std::map<std::string, std::size_t> solveIndex_;
    };
    // A fluid region of a multi-region case: the multi-region solver sets
    // the time step and advances the region's time with its own.
    void regionIncrementTime(double deltaT);
    void logExecutionTime();
    // Wall time of setup, iterations and field writing, logged before End.
    void logTimingSummary();
    // With the environment variable VELA_PROFILE set: waits for the device
    // and charges the wall time since the previous mark to `phase`; the
    // totals are logged by logTimingSummary(). Does nothing otherwise.
    void profileMark(const char* phase);
    linalg::LinearSolver& linearSolver(const std::string& name);
    // Numbers in the log use the controlDict writePrecision, as OpenFOAM.
    int logPrecision() const;
    std::string num(double x) const;

    // ---- moving mesh (pimpleFoam with a dynamicMeshDict) ----
    // Reads constant/dynamicMeshDict (when setup_.movingMesh) and creates
    // the mesh-face velocity Uf.
    void createMeshMotion(double t0);
    // Reads constant/dynamicMeshDict (when setup_.refiningMesh) and creates
    // the refinement of a dynamicRefineFvMesh (a rebuilt solver continues
    // the previous solver's).
    void createRefinement();
    void setupMeshMotion();
    // mesh.update() of the first outer corrector: moves the points to the
    // current time, updates the geometry, the mesh fluxes and the moving
    // walls, and with correctPhi makes phi the corrected absolute flux of
    // Uf, then relative to the mesh motion.
    void moveMesh(bool correctPhi, bool finalIter);
    void stitchedFaceVelocity(const NonConformalStitchLayout& layout, bool newStep);
    void checkMovingNonConformalCouples() const;
    // PIMPLE correctMeshPhi on moving non-conformal couples: the corrector
    // (null when off) and the corrected new mesh flux of the last move.
    std::unique_ptr<NonConformalMeshPhiCorrection> meshPhiCorrection(double deltaT);
    Array<scalar> correctedMeshPhi_;
    // remapStitchedFaceFields, then the patch values of the couples
    // between regions (the eddy viscosity too).
    void remapStitchedFields(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after, double dt);
    void remapStitchedFaceFields(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                                 double deltaT);
    // The derived solver's own face fields mapped across a new stitch (the
    // fluxes conservatively, the face velocities by value): the Euler
    // phases' fluxes and face velocities.
    virtual void remapSolverStitchedFaceFields(const NonConformalStitchLayout&, const NonConformalStitchLayout&) {}
    // OpenFOAM CorrectPhi: phi made divergence free by a pcorr Laplacian
    // (the compressible solvers: by a pcorr equation with psi ddt(pcorr)).
    virtual void correctPhiAfterMotion();
    // Whether CorrectPhi runs after the motion (its correctUphiBCs evaluates
    // the patches that fix U); moveMesh(true, ...) also serves solvers that
    // only want the absolute flux Sf & Uf (DPMFoam with correctPhi off).
    virtual bool correctPhiRuns() const { return true; }
    // fvc::makeRelative of the solver's flux phi after a move: phi -=
    // meshPhi, or for a mass flux phi -= interpolate(rho)*meshPhi.
    virtual void makeFluxRelative(fv::surfaceScalarField& phi, scalar sign = 1) { makeRelative(phi, sign); }
    // Whether this solver's Crank-Nicolson time derivatives on a moving mesh
    // follow OpenFOAM's (validated: pimpleFoam, interFoam, interIsoFoam);
    // the others refuse the scheme there.
    virtual bool crankNicolsonOnMovingMesh() const { return false; }
    // Moving-mesh fields written at write times (meshPhi, Uf or rhoUf, the
    // motion solver's fields) and the moved points.
    void appendMeshMotionData(std::vector<io::FieldData>& data) const;
    void writeMovedPoints() const;
    // fvc::correctUf: Uf = interpolate(U) with its normal part from the
    // (absolute) flux phi, or from phiAbsolute when given.
    void correctUf(const fv::surfaceScalarField* phiAbsolute = nullptr);
    // phi -= meshPhi (fvc::makeRelative) and its inverse.
    void makeRelative(fv::surfaceScalarField& phi, scalar sign = 1);
    // fvc::meshPhi(U): the mesh flux, or with a Crank-Nicolson ddt(U) its
    // off-centred average, which changes on every call (OpenFOAM evaluates
    // the scheme's stored average again on each use).
    // timeIndex >= 0: evaluated as in that time step (rhoPimpleFoam asks
    // for divrhoU before the time is incremented).
    const Array<scalar>& ddtMeshPhi(long long timeIndex = -1);
    // OpenFOAM's mesh.moving() with a Crank-Nicolson mesh flux: true once
    // the mesh flux has been asked for after a move.
    bool ddtMeshPhiStarted() const { return meshPhiCNExists_; }
    bool crankNicolsonMeshPhi() const { return meshPhiPsi_ >= 0; }
    // movingWallVelocity's updateCoeffs on every such U patch (each calls
    // fvc::meshPhi(U) once). With a Crank-Nicolson ddt(U) the solvers call it
    // wherever OpenFOAM updates U's boundary coefficients.
    // Returns whether U has such a patch.
    // (field: another velocity than U, e.g. an Euler phase's)
    bool updateMovingWallVelocity(bool atRest = false, fv::volVectorField* field = nullptr);
    bool stitchedOriginalPatch(label i) const;
    void stitchedWallVelocity(label i, double dt, Array<Vec3>& up);
    // OpenFOAM's updateCoeffs/evaluate cycle of movingWallVelocity with a
    // Crank-Nicolson ddt(U): the coefficients update (one fvc::meshPhi(U)
    // call per patch) unless already updated since U's boundary was last
    // evaluated; thenEvaluate: U's boundary is evaluated right after
    // (correctBoundaryConditions), else it stays updated (an fvMatrix
    // constructor). Returns whether U has such a patch.
    bool refreshMovingWallsCN(bool thenEvaluate) {
        if (!crankNicolsonMeshPhi() || !meshMoving()) return false;
        bool any = movingWallsCNAny_;
        if (!movingWallsCNUpdated_) {
            any = movingWallsCNAny_ = updateMovingWallVelocity();
            if (any) U_->correctFixedValueBoundaries();
            movingWallsCNUpdated_ = true;
        }
        if (thenEvaluate) movingWallsCNUpdated_ = false;
        return any;
    }
    bool meshMoving() const { return motion_ != nullptr; }
    // OpenFOAM 13 movingMappedWallVelocity: the velocities of the neighbour
    // region's faces (its original faces, one per stitched face), or false
    // when that region does not move (the values stay). Set by the
    // multi-region solver.
    using MappedWallVelocityFn = std::function<bool(const std::string& region, const std::vector<int>& nbrPolyFaces,
                                                    double deltaT, std::vector<Vec3>& Up)>;
    void setMappedWallVelocity(MappedWallVelocityFn fn) { mappedWallVelocity_ = std::move(fn); }
    // The mesh at its current points (the moved mesh of a moving mesh).
    const PolyMesh& currentPolyMesh() const { return movedMesh_ ? *movedMesh_ : *polyMesh_; }
    // A dynamic mesh (moving or refining): the mesh-face velocity Uf exists
    // and the pressure equation's flux correction uses its old time level.
    bool meshDynamic() const { return motion_ != nullptr || refinement_ != nullptr; }
    // OpenFOAM 13/14 mesh.topoChanging(): a topology changer (refiner, meshToMesh).
    bool foundationTopoChanging() const {
        return io::foundationDialect() && (refinement_ != nullptr || meshToMesh_ != nullptr);
    }

    // ---- adaptive refinement (dynamicRefineFvMesh; pimpleFoam, interFoam) ----
    // After each change of the mesh the solver is rebuilt on the new mesh:
    // run() returns with a ResumeState (the mapped fields are served to the
    // new solver through an io::CaseOverlay), and the new solver continues
    // the time step after resume().
    std::unique_ptr<ResumeState> takeResumeState();
    void resume(std::unique_ptr<ResumeState> state);
    // Start of a time step (after the time increment): the refinement
    // update. True if the mesh changed: run() must return.
    bool refineMesh();
    // A value computed on the mesh the run started from: with adaptive
    // refinement, `value` the first time, the stored one in a solver rebuilt
    // on a refined mesh (OpenFOAM computes it once).
    scalar startValue(const std::string& name, scalar value);
    // The cell field named by the refinement controls (null if unknown).
    virtual const fv::volScalarField* refinementField(const std::string& name) const;
    // CorrectPhi after a topology change: phi from the mapped Uf, made
    // divergence free.
    void correctPhiTopoChange();
    // OpenFOAM 13/14: CorrectPhi steps the PIMPLE control's non-orthogonal
    // loop with finalIter false, which leaves the solution control non-final
    // until the pressure correctors start, so the predictors after a flux
    // correction take their non-Final solver settings and relaxation factors
    // (v1912/v2412 restore it). False when the flux was corrected in a
    // Foundation case. Control: VELA_CORRECTPHI_FINAL_PREDICTORS=1.
    static bool foundationPredictorsFinal(bool correctedPhi);

    // ---- layer addition/removal (dynamicMotionSolverTopoFvMesh) ----
    // Reads constant/polyMesh/meshModifiers (a rebuilt solver continues the
    // previous solver's modifiers and initial points).
    void createLayerTopology();
    // Start of a time step (after the time increment): the modifiers'
    // check on the current points. True if the mesh changed: run() must
    // return (the solver is rebuilt as for adaptive refinement).
    bool changeLayerTopology();
    // The services of the mesh motion solvers (moving_mesh.cpp).
    MotionSolveServices motionServices(bool logSolves);
    // Writes the changed mesh (polyMesh, points0) at write times.
    void writeLayerMesh() const;

    // ---- OpenFOAM 13 meshToMesh topology changer ----
    // Reads topoChanger (a rebuilt solver continues the previous solver's).
    void createMeshToMesh();
    // Start of a time step (after the time increment): at the changer's
    // times, the fields are mapped to the mesh of constant/meshes/<time>
    // and the solver is rebuilt on it. True if so: run() must return.
    bool changeMeshToMesh();
    // The undecomposed and processor mesh directories of a decomposed run's
    // current meshes after a meshToMesh swap (empty before one).
    std::pair<std::string, std::string> meshToMeshMeshDirs() const;
    bool changeMeshToMeshDecomposed(const std::string& meshTimeName, const std::string& regionDir,
                                    const std::string& dir, PolyMesh tgt, io::MeshExtras extras);
    std::vector<io::FieldData> meshToMeshFieldData();
    bool finishMeshToMesh(const MeshToMeshMapping& m, PolyMesh&& tgt, io::MeshExtras&& extras, const std::string& dir,
                          std::vector<io::FieldData>* mapped = nullptr,
                          const std::function<void(io::FieldData&)>* mapFn = nullptr);
    bool meshToMeshActive() const { return meshToMesh_ != nullptr; }
    // Writes the swapped mesh at the first write time after a swap.
    void writeMeshToMeshMesh() const;
    // ---- split cyclicAMI faces (v2412 dynamicMotionSolverFvMeshAMI) ----
    void createAmiTopology();
    // Start of a time step: the AMI of the original faces at the new
    // points, the mesh with the faces split 1-to-1 (at the current points).
    // True: run() must return (the solver is rebuilt as for refinement).
    bool changeAmiTopology();
    void writeAmiMesh() const;
    // Fields of the snapshot a rebuilt solver starts from (the written
    // fields plus solver state that is not written, e.g. interFoam's rAU).
    virtual void snapshotExtraData(std::vector<io::FieldData>& /*data*/) const {}
    // Names of the lazily created old-time levels that exist (carried over a
    // refinement) and their restoration in the rebuilt solver, from the
    // mapped current values.
    virtual void oldTimeLevelNames(std::vector<std::string>& /*names*/) const {}
    // Crank-Nicolson counters carried across a solver rebuild.
    void carryCrankNicolson(ResumeState& st) const;
    void adoptCrankNicolson(const ResumeState& st);
    void carryOptionStates(ResumeState& st) const;
    void adoptOptionStates(const ResumeState& st);
    virtual void restoreOldTimeLevels(const std::vector<std::string>& /*names*/) {}
    // Solver state carried over a mesh swap that is not a field (flags,
    // counters), and its restoration at the end of resume().
    virtual void saveSolverState(std::vector<double>& /*state*/) const {}
    virtual void restoreSolverState(const std::vector<double>& /*state*/) {}
    // The fields written at write times.
    std::vector<io::FieldData> collectFieldData(bool snapshot) const;
    // Writes the refined mesh (polyMesh, cellLevel, pointLevel) at write times.
    void writeRefinedMesh() const;

protected:
    // Set-up variants for solvers built on this class.
    struct Setup {
        // The solved pressure field: p, or p_rgh (interFoam).
        std::string pressureName = "p";
        // transportProperties describes two phases (interFoam): the derived
        // solver reads it, supplies the viscous stress and the mixture
        // viscosity, and creates the momentum transport model.
        bool twoPhase = false;
        // Compressible solvers (vela/solvers/compressible.hpp): no
        // transportProperties is read, the momentum transport is set up by the
        // derived solver, and transient runs need no pressure reference
        // (OpenFOAM pressureControl).
        bool compressible = false;
        // A fluid region of a multi-region case: files are read from (and
        // written to) the region's directories, and the multi-region solver
        // drives the time loop (no function objects).
        std::string region = {};
        // An incompressible mixture with a compressible-form momentum
        // transport (driftFluxFoam): `compressible` for the models, but the
        // pressure still needs a reference level.
        bool pressureReference = false;
        // Solvers of a given velocity field (scalarTransportFoam, potentialFoam,
        // laplacianFoam): no pressure field (p() is an unwritten zero
        // placeholder), no transportProperties viscosity and no momentum
        // transport model are read; U is read only if `readU`.
        bool passive = false;
        bool readU = true;
        // No MRF zones or finite-volume options are read (moveDynamicMesh
        // creates neither).
        bool noOptions = false;
        // No pressure field (boundaryFoam): p() is an unwritten zero
        // placeholder, the rest (transport, turbulence) is read as usual.
        bool readP = true;
        // phi is written with U (boundaryFoam's phi is never written).
        bool writePhi = true;
        // The flux's length dimension: 3 (a volume flux), or 4 for
        // shallowWaterFoam's flux of hU.
        int phiLength = 3;
        // Moving meshes: write Uf (solvers without a mesh-face velocity do not).
        bool writeUf = true;
        // The file name of the mesh-face velocity (DPMDyMFoam: Ucf).
        std::string ufName = "Uf";
        // The solved velocity field (SRF solvers: Urel).
        std::string velocityName = "U";
        // The derived solver creates the momentum transport model itself
        // (createTurbulence with its own velocity: the SRF solvers' absolute U).
        bool deferTurbulence = false;
        // The solver can move the mesh (constant/dynamicMeshDict with a
        // dynamicMotionSolverFvMesh; pimpleFoam). Others refuse such cases.
        bool movingMesh = false;
        // OpenFOAM 13 non-conformal couples on a moving mesh are stitched
        // again at every move, with the face fields mapped across the new
        // stitch (pimpleFoam / incompressibleFluid); else they run as
        // cyclicAMI pairs.
        bool stitchMovingCouples = false;
        // A pressure without a fixed level gets no reference cell
        // (setRefCell): dnsFoam sets none and solves the singular equation.
        bool noPressureReference = false;
        // dnsFoam's PISO loop: always a momentum predictor, no
        // non-orthogonal correctors, and never the "Final" pressure solver
        // (its loop never completes pisoControl's non-orthogonal count).
        bool plainPiso = false;
        // Overset solvers (overPimpleDyMFoam): dynamicOversetFvMesh meshes.
        bool overset = false;
        // The solver refines meshes (a dynamicRefineFvMesh).
        bool refiningMesh = false;
        // The solver rescales cyclicACMI faces by their v2412 `scale` at
        // every time step (fv::AcmiScaling; interFoam).
        bool acmiScale = false;
        // ... also a moving mesh (an OpenFOAM Foundation mover with the
        // refiner topology changer; validated: incompressibleVoF).
        bool movingRefinement = false;
        // The solver swaps meshes (OpenFOAM 13's meshToMesh topology
        // changer with a mover; pimpleFoam).
        bool meshToMesh = false;
        // The solver adds and removes cell layers
        // (dynamicMotionSolverTopoFvMesh; pimpleFoam).
        bool layerChanges = false;
        // An engine mesh (coldEngineFoam, XiEngineFoam): the motion of
        // constant/engineGeometry instead of a dynamicMeshDict.
        bool engineMesh = false;
        // The solver tracks free surfaces (interfaceTrackingFvMesh; pimpleFoam).
        bool interfaceTracking = false;
        // The velocity and flux of one phase of a multiphase solver
        // (DPMFoam's continuous phase): U.<phase> and phi.<phase>.
        std::string phase = {};
    };
    IncompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                         const Setup& setup);
    IncompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                         bool compressible);
    // Further scalar fields for function objects and boundary conditions
    // (T, rho, alpha, ...).
    virtual const fv::volScalarField* findExtraScalarField(const std::string& /*name*/) const { return nullptr; }
    // Function objects with `region <name>`: the host of a region this
    // solver owns (a surface film), made on first use; null if none.
    virtual functionObjects::Host* regionFunctionObjectHost(functionObjects::Host& primary, const std::string& region) {
        return regionHostHook ? regionHostHook(primary, region) : nullptr;
    }
    // The surface film's region name (filmFlux); empty without a film.
    virtual std::string filmRegionName() const { return {}; }

public:
    // A multi-region solver's other regions (solid regions of
    // chtMultiRegionFoam) for the function objects this solver runs.
    std::function<functionObjects::Host*(functionObjects::Host&, const std::string&)> regionHostHook;

protected:
    // porousSimpleFoam's porosityProperties zones (forces' porosity).
    virtual std::vector<const fv::FvOption*> porosityZones() const { return {}; }
    // Further face-flux fields for function objects (rhoPhi).
    virtual const fv::surfaceScalarField* findExtraSurfaceField(const std::string& /*name*/) const { return nullptr; }
    // The phaseForces function object's fields of one phase (reacting
    // Euler solvers); false if the solver has none.
    virtual bool phaseForceFields(const std::string& /*phase*/, std::vector<io::FieldData>& /*out*/) { return false; }
    // The wallBoilingProperty function object's field (OpenFOAM 13
    // multiphaseEuler); false if the solver has none.
    virtual bool phaseYPlusPatch(const std::string& /*phase*/, label /*patchi*/, scalar* /*out*/) const {
        return false;
    }
    virtual bool wallBoilingPropertyField(const std::string& /*property*/, io::FieldData& /*out*/) const {
        return false;
    }
    virtual bool phaseMapField(io::FieldData& /*out*/) const { return false; }
    // A population balance for the sizeDistribution function object.
    virtual bool populationBalanceView(const std::string& /*name*/,
                                       functionObjects::PopulationBalanceView& /*out*/) const {
        return false;
    }
    // Further fields written at write times.
    virtual void extraWriteData(std::vector<io::FieldData>& /*data*/) const {}
    // Further files written into the time directory at write times
    // (lagrangian clouds).
    virtual void writeExtraFiles(const std::string& /*timeDir*/) const {}
    virtual const thermo::FluidThermo* fluidThermo() const { return nullptr; }
    virtual const thermo::Chemistry* chemistryModel() const { return nullptr; }
    // The specie diffusivity DEff of a multi-component mixture (the
    // thermophysical transport's, the same for every specie); null without.
    virtual std::unique_ptr<fv::volScalarField> speciesDiffusivityField() const { return nullptr; }
    virtual std::unique_ptr<fv::surfaceScalarField> heatFluxField() const { return nullptr; }
    // Lagrangian clouds for function objects (particle solvers).
    virtual std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const { return {}; }
    // -postProcess: reads the solver's other fields of time `t` (after p, U,
    // phi and the turbulence fields).
    virtual void reloadExtraFields(const std::string& /*t*/) {}
    // Fields whose old-time level the solver keeps (U and the transported
    // turbulence fields; compressible solvers add theirs).
    virtual bool keepsOldTime(const std::string& name) const;
    // Compressible solvers: the density and laminar dynamic viscosity the
    // momentum transport models use, and fvm::ddt(rho, psi) for their
    // equations (models::TransportServices).
    virtual const fv::volScalarField* densityField() const { return nullptr; }
    virtual const fv::volScalarField* dynamicViscosityField() const { return nullptr; }
    // The density of the forces on moving bodies (sixDoFRigidBodyMotion's
    // rho): the density field, also in solvers whose transport models see
    // none (interFoam).
    virtual const fv::volScalarField* forceDensityField() const { return densityField(); }
    virtual void addRhoDdt(fv::fvScalarMatrix& /*eqn*/, const fv::volScalarField& /*psi*/) {}
    // The hydrostaticPressure function object (buoyant p_rgh solvers):
    // empty once done, else why not.
    virtual std::string hydrostaticPressure(const functionObjects::HydrostaticPressureRequest& /*r*/) {
        return "the solver has no p_rgh, gh and thermo (buoyant solvers only)";
    }
    virtual void addRhoDdt(fv::FvMatrix<SymmTensor>& /*eqn*/, const fv::VolField<SymmTensor>& /*psi*/) {}
    // Two-phase solvers: the mixture's laminar kinematic viscosity.
    virtual const fv::volScalarField* laminarViscosityField() const { return nullptr; }
    // interFoam: the mixture density of the forces function objects.
    virtual const fv::volScalarField* mixtureForceDensityField() const { return nullptr; }
    // A face-flux field the solver registers but never sets (v1912
    // interFoam's alphaPhiUn, zero for scalarTransport).
    virtual bool zeroFluxField(const std::string& /*name*/) const { return false; }
    // p_rgh solvers: the density of p = p_rgh + rho gh and of the buoyancy
    // force (rho, or the Boussinesq rhok), the density weighting the
    // pressure equation's flux correction (null: none), and the per-cell
    // 1/deltaT of local time stepping (null: none).
    virtual const fv::volScalarField& pRghDensity() const;
    virtual const fv::volScalarField* ddtCorrDensity() const { return nullptr; }
    virtual const scalar* localRDeltaT() const { return nullptr; }
    // The flux of the momentum transport model's equations: phi, or the
    // mass flux rhoPhi of compressibleInterFoam's mixture model.
    virtual const fv::surfaceScalarField& turbulenceFlux() const { return *phi_; }
    // Phase models (DPMFoam): the volumetric flux of the model's divU.
    virtual const fv::surfaceScalarField* turbulenceVolumetricFlux() const { return nullptr; }
    // Creates and validates the momentum transport model (the compressible
    // solvers call it once their density exists).
    // Uturb: the velocity the model sees (default: the solved U). Phase
    // models of Euler-Lagrange solvers are never validated (nut keeps its
    // file values until the first correct).
    void createTurbulence(fv::volVectorField* Uturb = nullptr, bool validate = true);
    // The model's field-name suffix (ModelContext::solverSuffix) and the flux
    // name of the momentum convection scheme, div(<name>,U): set by the
    // adjoint optimisation's primal solvers with useSolverNameForFields.
    std::string turbulenceSuffix_;
    std::string momentumPhiName_ = "phi";

    // ---- moving mesh (see the public methods) ----
    std::unique_ptr<fv::MeshMotion> motion_;
    std::unique_ptr<LaplacianMotion> laplacianMotion_;      // Laplacian motion solvers
    std::unique_ptr<InterfaceTracking> interfaceTracking_;  // interfaceTrackingFvMesh
    // Its bulk surfactant concentration C (a soluble surfactant), solved in
    // the mesh update.
    std::unique_ptr<fv::volScalarField> surfactantC_;
    io::FieldData surfactantCData_;
    long long surfactantCIndex_ = -1;
    void setupBulkSurfactant();
    // dynamicMultiMotionSolverFvMesh: per part, its Laplacian solver (null
    // for a solid body).
    std::vector<std::unique_ptr<LaplacianMotion>> partMotions_;
    // sixDoFRigidBodyMotion: the body (made at the first move) and the fluid
    // force on its patches.
    std::unique_ptr<BodyMotion> bodyMotion_;
    // A solver rebuilt after a refinement of a mesh moved by a body: the
    // body state to continue from and the run's start time (its
    // pointDisplacement conditions).
    std::vector<double> carriedBodyState_;
    std::vector<double> carriedBodyWeights_;     // OpenFOAM's mapped point weights
    std::vector<Vec3> carriedBodyDisplacement_;  // and point displacements
    std::string bodyStartTime_;
    std::vector<std::unique_ptr<functionObjects::PatchForces>> bodyForces_;
    // Patch forces of sixDoFRigidBodyDisplacement point conditions, by patch.
    std::map<label, std::unique_ptr<functionObjects::PatchForces>> bcForces_;
    // Forces on sets of patches for fvOptions (OpenFOAM 14 propellerDisk).
    std::map<std::string, std::unique_ptr<functionObjects::PatchForces>> optionForces_;
    void moveBodies(bool firstIter);
    // The body motion's new points (it is made on the first call).
    std::vector<Vec3> bodyPoints(const fv::MeshMotion& motion, bool firstIter);
    void ensureBodyMotion(const fv::MeshMotion& motion);
    const BodyMotion* startedBodyMotion();
    // Velocities bodies publish (sixDoF CofGvelocity) for drivenLinearMotion.
    std::map<std::string, Vec3> publishedVelocities_;
    // v2412 cOfGdisplacement: each body's summed centre-of-rotation moves.
    std::map<std::string, Vec3> publishedDisplacements_;
    functionObjects::Host& functionObjectHost();
    void writeBodyState() const;
    std::unique_ptr<PolyMesh> movedMesh_;  // the mesh at the current points
    MappedWallVelocityFn mappedWallVelocity_;
    std::vector<Vec3> meshPoints0_;  // the points of constant/polyMesh
    // Decomposed runs: the couplings of a (moved) mesh, processor and split
    // AMI patches included, and the AMI halo of its split AMI weights.
    std::function<Couplings(const PolyMesh&, std::shared_ptr<const parallel::AmiHalo>*, label*)> decomposedCouplings_;
    // Decomposed runs with non-conformal couples: the whole mesh, stitched
    // on every processor (parallel/split_ncc).
    std::shared_ptr<parallel::DecomposedNcc> nccDecomposed_;
    std::vector<Vec3> stepStartPoints_;  // the points at the start of the time step
    long long motionTimeIndex_ = -1;     // time step of the last move
    Array<Vec3> Uf_, UfOld_;             // mesh-face velocity and its old time level
    // A compressible solver rebuilt on a swapped mesh (meshToMesh): the
    // mapped rho*U (OpenFOAM 13's rhoU), which the first move's stitch
    // interpolates onto the non-conformal faces.
    std::unique_ptr<fv::VolField<Vec3>> mappedRhoU_;
    // OpenFOAM 13 zone generators with moveUpdate (constant/zonesGenerator),
    // checked after every mesh motion (checkMoveUpdateZones).
    std::shared_ptr<const io::Dictionary> moveUpdateZones_;
    bool moveUpdateZonesRead_ = false;
    void checkMoveUpdateZones();
    Array<Vec3> UfOldOld_;  // and the level before (backward ddt)
    int nOldUf_ = 0;        // old levels of Uf stored (0..2)
    // appendOldTimeData for a refinement snapshot: a restart's pending old
    // levels count too.
    mutable bool snapshotOldLevels_ = false;
    // The compressible solvers keep the face momentum rhoUf in Uf_ (created
    // by the solver once rho exists, written as rhoUf).
    bool momentumUf_ = false;
    bool ddtUKnown_ = false, ddtUBackward_ = false;  // ddt(U) scheme (moving meshes); none: Euler
    // A face velocity Uf kept on a static mesh too (v2412
    // compressibleInterIsoFoam: createUf.H, ddtCorr(U, Uf), written).
    bool staticUf_ = false;
    // OpenFOAM 13 incompressibleFluid with MRF zones on a static mesh: Uf
    // (constructed, corrected from the absolute flux after each pressure
    // corrector, used by ddtCorr(U, phi, Uf), read and written as Uf/Uf_0).
    bool mrfUf_ = false;
    // OpenFOAM 13/14 incompressible with MRF zones on a moving or changing
    // mesh: Uf corrected from MRF.absolute(phi) and ddtCorr(U, phi, Uf)
    // on every face, as on a static mesh (mrfUf_).
    bool foundationDynamicMrf() const;
    // The same for the motion correction, two-phase (VoF) solvers included.
    bool foundationDynamicMrfMotion() const;
    // OpenFOAM 13/14 with MRF zones (compressible and p_rgh solvers): Sf &
    // Uf.oldTime() (rhoUf) and its old level for ddtCorr. At the run's start
    // Uf is the file's Uf or interpolate(U); after, the absolute flux of each
    // step's end (fvc::correctUf/correctRhoUf).
    Array<scalar> mrfP0_, mrfP00_;
    long long mrfPIndex_ = -1;
    // The p_rgh flux correction on a moving mesh takes the old relative
    // flux (fvc::ddtCorr(U, phi)), not the old Uf (fvc::ddtCorr(U, phi, Uf)).
    bool ddtCorrOldPhiOnMovingMesh_ = false;
    bool writeFaceVelocity_ = true;  // Uf/rhoUf written (not by rhoCentralDyMFoam)
    Array<scalar> meshPhi_;          // swept volume / deltaT per face
    // fvc::meshPhi(U) with a Crank-Nicolson ddt(U) (OpenFOAM's
    // CrankNicolsonDdtScheme::meshPhi): the mesh flux of the previous step,
    // its running average meshPhiCN_0 (created at the first use, advanced on
    // every later use, not once per step) and the last result.
    Array<scalar> meshPhiOld_, meshPhiCN0_, meshPhiCN_;
    long long meshPhiCNStart_ = -1;  // time index meshPhiCN_0 was created in
    // the time index in which it is not advanced (its creation step; the
    // start step when read on a restart, with meshPhiCNStart_ two before)
    long long meshPhiCNHold_ = -1;
    bool meshPhiCNExists_ = false;
    // OpenFOAM 13: meshPhi's old level exists (asked for once).
    bool meshPhiOldSeen_ = false;
    bool movingWallsCNUpdated_ = false, movingWallsCNAny_ = false;
    scalar meshPhiPsi_ = -1;  // ocCoeff of ddt(U); < 0: not Crank-Nicolson
    // fvc::meshPhi(U) with a backward ddt(U): c meshPhi - c00 (previous
    // step's meshPhi); empty when it equals meshPhi_ (Euler).
    Array<scalar> meshPhiPrev_;
    int movesThisRun_ = 0;  // time steps that moved the mesh in this run
    Array<scalar> meshPhiDdt_;
    bool meshPhiBackward_ = false;
    // interFoam with correctPhi: 1/A of the last pressure corrector (1 at
    // the start), whose interpolate is CorrectPhi's rAUf; null: rAUf = 1.
    std::unique_ptr<fv::volScalarField> motionRAU_;
    // CorrectPhi with a divergence (compressibleInterDyMFoam): pcorr is
    // fixed where this pressure fixes its value (default: the solved
    // pressure), and laplacian(rAUf, pcorr) == div(phi) - divU per cell.
    const fv::volScalarField* correctPhiPressure_ = nullptr;
    const Array<scalar>* correctPhiDivU_ = nullptr;
    // interPhaseChangeDyMFoam: the divergence of the step-start absolute
    // flux, which correctPhiDivU_ points at.
    Array<scalar> correctPhiDivUOwned_;
    // CorrectPhi logs the continuity errors (off for cavitatingDyMFoam).
    bool correctPhiContinuityErrs_ = true;
    // CorrectPhi on the mass flux interpolate(rho) phi, divided back
    // afterwards (cavitatingDyMFoam).
    const fv::volScalarField* correctPhiRho_ = nullptr;
    // A restart of a moving mesh: the movingWallVelocity values at rest
    // (OpenFOAM's initial correctUphiBCs).
    void restartMovingWalls();
    // correctUphiBCs before a restart's initial flux correction: the flux
    // of every patch that fixes U becomes U & Sf, with moving walls taking
    // the written mesh flux (meshPhi).
    void restartFixedValueFluxes();
    // Adaptive refinement: the refinement engine (kept across rebuilds), the
    // mesh changed at the start of this time step, the solver was rebuilt
    // in this time step (run() continues it), and the state a rebuild
    // hands over.
    std::shared_ptr<MeshRefinement> refinement_;
    std::shared_ptr<LayerTopology> layers_;
    std::shared_ptr<MeshToMeshChanger> meshToMesh_;
    std::shared_ptr<AmiTopology> amiTopo_;
    bool topoChanged_ = false;
    bool resuming_ = false;
    std::unique_ptr<ResumeState> resumeOut_;

public:
    // OpenFOAM 13 `solver functions` (subSolver incompressibleFluid): the
    // flow is read and kept, the mesh moves, only the function objects run
    // and only what they make is written (plus uniform/time).
    bool functionsModule() const { return functionsModule_; }
    // The functions module's clouds fvModel function is this solver's cloud.
    virtual bool runsCloudsModel() const { return false; }

protected:
    bool functionsModule_ = false;
    // OpenFOAM 13 fvMesh::move evaluates no field (v1912's
    // dynamicMotionSolverFvMesh::update corrects U): a moving wall keeps its
    // values until U is next solved (shockFluid).
    bool moveKeepsUBoundary_ = false;

    class SolverServices;
    class FunctionObjectHost;
    Setup setup_;
    bool hasPressure() const { return !setup_.passive && setup_.readP; }
    bool compressible_ = false;
    std::ostream& log_;
    std::string algorithm_;
    io::Case case_;
    const PolyMesh* polyMesh_ = nullptr;  // owned by case_
    std::unique_ptr<FvMesh> mesh_;
    bool unreadScanned_ = false;
    Array<Vec3> cnCorrU_, cnCorrUB_;
    Array<scalar> cnCorrPhi_;
    // Moving meshes: Uf's old-old level and its Crank-Nicolson time
    // derivative (OpenFOAM's ddtCorrDdt0(Uf)); cnCorrPhiUf() gives
    // Sf & ddtCorrDdt0(Uf) through the current faces.
    Array<Vec3> cnCorrUf_;
    Array<scalar> cnCorrPhiUf() const;
    long long cnCorrIndex_ = -1, cnCorrSteps_ = 0;
    // Crank-Nicolson flux correction: the time index of its first advance
    // (v1912 creates phi's old-old level there, and writes phi_0 from the
    // next step on), or 0 after a restart that read phi_0.
    long long cnCorrFirstAdvance_ = -1;
    // OpenFOAM 13: the flux-correction ddt0 fields advance once per step.
    long long cnCorrEvaluated_ = -1;
    bool cnCorrRestarted_ = false;
    // Crank-Nicolson ddt0 fields by name.
    std::map<std::string, CnDdt0<scalar>> cnScalar_;
    std::map<std::string, CnDdt0<Vec3>> cnVector_;
    std::unique_ptr<fv::FvContext> ctx_;
    fv::FvSchemes schemes_;
    std::unique_ptr<RunTime> time_;

    io::FieldData Udata_, pdata_;
    // activeBaffleVelocity and activePressureForceBaffleVelocity walls
    // (OpenFOAM v1912): a zero fixedValue for U whose wall shares its faces
    // with a cyclic pair. Once per time step, at the first momentum matrix,
    // updateActiveBaffles moves the open fraction with the pressure across
    // the cyclic and rescales the face areas of the wall (1 - fraction) and
    // of both cyclic halves (fraction). Read from U by readActiveBaffles.
    struct ActiveBaffle {
        bool pressureForce = false;           // activePressureForceBaffleVelocity
        label wall = -1, cyc = -1, nbr = -1;  // patch indices
        std::vector<Vec3> initWallSf, initCyclicSf, nbrCyclicSf;
        scalar openFraction = 0, openingTime = 0, maxOpenFractionDelta = 0, minThresholdValue = 0;
        scalar orientation = 1;  // activeBaffleVelocity
        bool forceBased = false, opening = false, activated = false;
        long long curTimeIndex = -1;
        std::string pName = "p";
    };
    std::vector<ActiveBaffle> activeBaffles_;
    void readActiveBaffles();
    void updateActiveBaffles();
    // OpenFOAM v2412 cyclicACMI `scale` (a Function1 of time on the owner
    // patch): readAcmiScales evaluates it at the start time before the
    // geometry is built; once per time step, at the first momentum matrix,
    // updateAcmiScales evaluates it at the new time and, when it changed,
    // rescales the face areas of both halves and their nonOverlapPatches
    // (cyclicACMIPolyPatch::updateAreas; cell volumes, weights and delta
    // coefficients are kept, and so is the wall distance).
    struct AcmiScale {
        label patch = -1;
        std::unique_ptr<fv::Function1<scalar>> fn;
    };
    std::vector<AcmiScale> acmiScales_;
    long long acmiScaleTimeIndex_ = -1;
    void readAcmiScales(double t0);
    void updateAcmiScales();
    std::unique_ptr<fv::volVectorField> U_;
    // OpenFOAM 13 isothermalFluid's netForce: the relaxed net
    // pressure-buoyancy force of the last p_rgh corrector, which the next
    // momentum predictor solves against (null: not used).
    std::unique_ptr<fv::volVectorField> netForce_;
    // SRF solvers build HbyA as a copy of the velocity with its conditions
    // (no constrainHbyA): assigning rAU*H keeps fixed values and blends
    // inletOutlet-type conditions, valueFraction*refValue + (1 -
    // valueFraction)*rAU*H.
    bool hbyaCopiesVelocity_ = false;
    std::unique_ptr<fv::volScalarField> p_;
    std::unique_ptr<fv::surfaceScalarField> phi_;
    std::unique_ptr<models::TransportServices> services_;
    std::unique_ptr<models::IncompressibleMomentumTransport> turbulence_;
    std::unique_ptr<io::TransportProperties> transportProps_;
    std::unique_ptr<io::TurbulenceProperties> turbulenceProps_;
    scalar nu_ = 0;
    bool nuIsField_ = false;  // generalised-Newtonian viscosity
    std::unique_ptr<fv::OptionsHost> optionsHost_;
    // Gravity (p_rgh solvers): g, hRef, gh, ghf and the static pressure p.
    Vec3 g_{};
    bool gravityRead_ = false;  // constant/g read (p_rgh solvers)
    scalar hRef_ = 0;
    std::unique_ptr<fv::volScalarField> gh_, pStatic_;
    std::unique_ptr<fv::surfaceScalarField> ghf_;
    std::unique_ptr<fv::MRFZoneList> mrf_;
    std::unique_ptr<fv::FvOptions> fvOptions_;

    // Old-time data for transient runs (boundary values of U and the flux,
    // which VolField's old-time storage does not keep).
    Array<Vec3> UoldB_, UoldOldB_;
    Array<scalar> phiOld_, phiOldOld_;
    // OpenFOAM 13 MRF runs: time index of the run's first step (Uf starts as
    // interpolate(U): no ddtCorr then).
    // Per ghost: 0 on cyclicAMI faces, which get no ddtCorr
    // (OpenFOAM's ddtCouplingCoeff), else 1; empty without such ghosts.
    Array<scalar> ddtCorrGhostMask_;
    bool ddtCorrGhostMaskSet_ = false;
    // ddtCorrGhostMask_ (built on first use), or null without such ghosts.
    // Coupled faces are FvMesh faces from nPolyInternalFaces on, in ghost order.
    const scalar* ddtCorrGhostMask();
    label nOldPhi_ = 0;
    bool restartOldTimesRead_ = false;
    // deltaT0 of <start>/uniform/time (0 without): OpenFOAM's Time holds it
    // until the first time increment, so ddt terms evaluated at setup use it.
    double restartDeltaT0_ = 0;
    Array<scalar> pPrevIter_, pPrevIterBoundary_;

    label pRefCell_ = -1;
    scalar pRefValue_ = 0;
    // OpenFOAM Foundation buoyant solvers: p = p_rgh + rho gh + pRef with
    // pRef from constant/pRef (v1912 has no such offset: 0).
    scalar foundationPRef_ = 0;
    scalar cumulativeContErr_ = 0;

    std::map<std::string, std::unique_ptr<linalg::LinearSolver>> solvers_;
    std::map<std::string, scalar> residuals_;
    std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>> solverPerf_;
    std::string startTimeName_;
    std::string fileStartTimeName_;  // postProcessing/<name>/<this>/ for tables
    bool postProcessing_ = false;    // -postProcess run
    bool stopRequested_ = false;     // by a function object (runTimeControl, abort)
    int stopAt_ = 0;                 // functionObjects::Host::StopAt
    long long stopIndex_ = 0;        // time index of the request
    double startTimeValue_ = 0;
    std::unique_ptr<FunctionObjectHost> foHost_;
    std::unique_ptr<functionObjects::FunctionObjectList> functionObjects_;
    std::chrono::steady_clock::time_point start_;
    double cpu0_ = 0;

    // Timing summary (logTimingSummary).
    std::chrono::steady_clock::time_point loopStart_, lastMark_;
    double setupSeconds_ = 0, writeSeconds_ = 0;
    long long nIterations_ = 0;
    bool profile_ = false;
    struct Phase {
        std::string name;
        double seconds = 0;
        long long kernels = 0, graphs = 0, graphNodeUpdates = 0, hostReductions = 0;
        long long copiesIn = 0, copiesOut = 0, bytesIn = 0, bytesOut = 0, allocations = 0;
        long long mpiCollectives = 0, haloExchanges = 0;
        double mpiSeconds = 0;
    };
    std::vector<Phase> phases_;
    // Counter values at the last profile mark.
    ExecCounters markExec_;
    mem::TransferCounters markMem_;
    void resetProfileMark();
};

class SimpleSolver : public IncompressibleSolver {
public:
    SimpleSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    // One SIMPLE iteration (without time increment / write).
    virtual void iterate();
    // OpenFOAM residualControl check on the last iteration's residuals.
    bool converged() const;

protected:
    SimpleSolver(const std::string& caseDir, std::ostream& log, const Setup& setup);
    // porousSimpleFoam and adjointShapeOptimizationFoam: always solve the
    // momentum predictor, no SIMPLEC.
    bool porous_ = false;
    // Called at the start of each SIMPLE iteration.
    virtual void beginIteration() {}
    // The SIMPLE controls: fvSolution SIMPLE, or (adjointOptimisationFoam)
    // the active primal solver's solutionControls when set.
    const io::Dictionary& dict() const;
    const io::Dictionary* solutionControls_ = nullptr;
    // Pressure-implicit porosity: trTU (set by the momentum assembly) and
    // the number of U = trTU & (H - grad(p)) updates replacing the solve.
    std::unique_ptr<fv::VolField<SymmTensor>> trTU_;
    label nUCorr_ = 0;
    void correctVelocityImplicit(fv::fvVectorMatrix& UEqn);
};

// overSimpleFoam: steady SIMPLE on an overset mesh. The mesh is updated
// once, at start-up (OpenFOAM createUpdatedDynamicFvMesh.H); the stencil,
// cellMask and interpolatedCells then stay fixed. Momentum is solved with
// -cellMask grad(p), HbyA = cellMask rAU H, rAUf = faceMask interpolate(rAU)
// and U = HbyA - rAU cellMask grad(p).
class OversetSimpleSolver : public SimpleSolver {
public:
    OversetSimpleSolver(const std::string& caseDir, std::ostream& log);
    ~OversetSimpleSolver() override;
    void iterate() override;

    // Building block (public: nvcc's device lambdas).
    void correctPressureOverset(fv::fvVectorMatrix& UEqn, label nNonOrthCorr);

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::shared_ptr<fv::Overset> overset_;
    Array<scalar> cellMask_, interpolatedCells_, faceMask_;
};

// porousSimpleFoam: simpleFoam with the porosity zones of
// constant/porosityProperties, whose resistance is added to the relaxed
// momentum matrix (pressure-explicit porosity) or, with SIMPLE/nUCorrectors
// > 0, to its tensorial diagonal (pressure-implicit porosity).
class PorousSimpleSolver : public SimpleSolver {
public:
    PorousSimpleSolver(const std::string& caseDir, std::ostream& log);
    ~PorousSimpleSolver() override;
    void addMomentumResistance(fv::fvVectorMatrix& UEqn) override;
    std::vector<const fv::FvOption*> porosityZones() const override {
        std::vector<const fv::FvOption*> out;
        for (const auto& z : zones_) out.push_back(z.get());
        return out;
    }

private:
    std::vector<std::unique_ptr<io::Dictionary>> zoneDicts_;
    std::vector<std::unique_ptr<fv::FvOption>> zones_;
};

class PimpleSolver : public IncompressibleSolver {
public:
    PimpleSolver(const std::string& caseDir, std::ostream& log);
    // movingMesh: whether the solver moves the mesh of a dynamicMeshDict
    // (pimpleFoam does; icoFoam and nonNewtonianIcoFoam do not).
    PimpleSolver(const std::string& caseDir, std::ostream& log, bool movingMesh);
    int run() override;
    // One time step (all outer and PISO correctors), after time increment.
    virtual void step();
    bool crankNicolsonOnMovingMesh() const override { return typeid(*this) == typeid(PimpleSolver); }

protected:
    // nonNewtonianIcoFoam corrects the viscosity at the start of each time
    // step (fluid.correct() before UEqn), so the written nu is the one the
    // step used; pisoFoam/pimpleFoam correct it after the pressure.
    bool viscosityAtStepStart_ = false;
    PimpleSolver(const std::string& caseDir, std::ostream& log, const Setup& setup);
    // SRFPimpleFoam: solves the momentum predictor whatever the dictionary says.
    bool alwaysSolveMomentum_ = false;
    static std::string case_dict_name(const std::string& caseDir);
    const io::Dictionary& dict() const;

    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    // co: the Courant number just computed for this time step.
    void setDeltaT(bool initial, scalar co);
    // OpenFOAM 13 incompressibleFluid local time stepping (ddt default
    // localEuler): the per-cell reciprocal time step "rDeltaT", set before
    // each step from the local Courant number (setRDeltaT.C).
    bool lts_ = false;
    long long ltsStartIndex_ = 0;
    // v2412: the firstIteration flag is kept for solverInfo residual fields.
    bool residualFlagTracked_ = false;
    std::unique_ptr<fv::volScalarField> rDeltaT_;
    // Decomposed runs: the processor patches the rDeltaT smoothing crosses.
    std::vector<parallel::ProcessorPatch> ltsProcs_;

public:
    // Public only because nvcc refuses extended __device__ lambdas in
    // private member functions.
    void setRDeltaT();
};

// nonNewtonianIcoFoam: PISO as icoFoam with the laminar viscosity of
// constant/transportProperties (Newtonian or generalised-Newtonian) and the
// momentum stress - laplacian(nu, U) - (grad(U) & grad(nu)).
class NonNewtonianIcoSolver : public PimpleSolver {
public:
    NonNewtonianIcoSolver(const std::string& caseDir, std::ostream& log);
    fv::fvVectorMatrix momentumStress(fv::volVectorField& U) override;

protected:
    NonNewtonianIcoSolver(const std::string& caseDir, std::ostream& log, const Setup& setup);
};

// SRFSimpleFoam / SRFPimpleFoam: the relative velocity Urel in the single
// rotating frame of constant/SRFProperties, with the Coriolis and
// centrifugal source Su = 2 omega ^ Urel + omega ^ (omega ^ (C - origin));
// the turbulence model sees the absolute U = Urel + omega ^ r, written too.
class SrfState;
// adjointShapeOptimizationFoam: simpleFoam with the porosity alpha (blockage
// Sp(alpha, U)) driven by the sensitivity Ua & U, and the adjoint SIMPLE
// corrector on Ua, pa and phia after each primal iteration.
class AdjointShapeSolver : public SimpleSolver {
public:
    AdjointShapeSolver(const std::string& caseDir, std::ostream& log);
    ~AdjointShapeSolver() override;
    fv::fvVectorMatrix momentumStress(fv::volVectorField& U) override;
    void updateDerivedVelocity() override;

protected:
    void beginIteration() override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;

private:
    io::FieldData Uadata_, padata_;
    std::unique_ptr<fv::volVectorField> Ua_;
    std::unique_ptr<fv::volScalarField> pa_, alpha_;
    std::unique_ptr<fv::surfaceScalarField> phia_;
    Array<scalar> paPrevIter_, paPrevIterBoundary_;
    label inletPatch_ = -1;
    scalar lambda_ = 0, alphaMax_ = 0;
    void zeroInletCells(scalar* s, Vec3* u) const;
};

class SrfSimpleSolver : public SimpleSolver {
public:
    SrfSimpleSolver(const std::string& caseDir, std::ostream& log);
    ~SrfSimpleSolver() override;
    fv::fvVectorMatrix momentumStress(fv::volVectorField& U) override;
    void updateDerivedVelocity() override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::unique_ptr<SrfState> srf_;
};
class SrfPimpleSolver : public PimpleSolver {
public:
    SrfPimpleSolver(const std::string& caseDir, std::ostream& log);
    ~SrfPimpleSolver() override;
    fv::fvVectorMatrix momentumStress(fv::volVectorField& U) override;
    void updateDerivedVelocity() override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::unique_ptr<SrfState> srf_;
};

// icoFoam: the same with a constant nu (the stress is -laplacian(nu, U)).
class IcoSolver : public NonNewtonianIcoSolver {
public:
    IcoSolver(const std::string& caseDir, std::ostream& log);

protected:
    IcoSolver(const std::string& caseDir, std::ostream& log, const Setup& setup);
};

// overPimpleDyMFoam: pimpleFoam on overset meshes (dynamicOversetFvMesh,
// inverseDistance stencil). Each step the mesh moves, the stencil is
// recomputed and the fields are interpolated; hole cells are masked out of
// the velocity and the fluxes (cellMask, faceMask); interpolated cells take
// their values from their donors through the matrix (vela/fv/overset.hpp).
class OversetPimpleSolver : public PimpleSolver {
public:
    OversetPimpleSolver(const std::string& caseDir, std::ostream& log);
    ~OversetPimpleSolver() override;
    void step() override;

    // Building blocks (public: nvcc's device lambdas).
    // After the mesh moved: new stencil, interpolated fields, masks, Uf and
    // phi (masked, relative).
    void updateOverset();
    void correctPressureOverset(fv::fvVectorMatrix& UEqn, bool finalInner, label nNonOrthCorr, bool ddtCorr);
    void solveMomentumOverset(fv::fvVectorMatrix& UEqn, bool finalIter);
    // localMin(cellMask) on the faces.
    Array<scalar> faceMask(const Array<scalar>& cellMask) const;
    Array<scalar> courantMaskV2412(const Array<scalar>& mask, const Array<scalar>& interp) const;
    // overPimpleDyMFoam's CourantNo.H: |phi| masked by localMin(cellMask);
    // the per-cell sum is a field whose boundary evaluation interpolates the
    // interpolated cells.
    void courantNumber(scalar& mean, scalar& max) const override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    std::shared_ptr<fv::Overset> overset_;
    Array<scalar> cellMask_, cellMaskOld_, interpolatedCells_, courantMask_;
    bool masksSet_ = false;
    // v2412: cellMask.oldTime() is first asked for after the first step's
    // setCellMask, so that step's old mask is the new one.
    bool oldMaskIsNew_ = false;
    bool courantStencilLive_ = true;
    bool adjustFringe_ = false;
    // The last corrector's H, rAU, HbyA and phiHbyA, written as OpenFOAM
    // does at write times.
    std::unique_ptr<fv::volVectorField> lastH_, lastHbyA_;
    std::unique_ptr<fv::volScalarField> lastRAU_;
    std::unique_ptr<fv::surfaceScalarField> lastPhiHbyA_;
};

}  // namespace vela::solvers
