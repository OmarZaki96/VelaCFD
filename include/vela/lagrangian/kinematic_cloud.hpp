// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// A kinematic particle cloud (OpenFOAM v1912's basicKinematicCloud /
// basicKinematicCollidingCloud without collisions), read from
// constant/<name>Properties:
//   - parcels move by barycentric tracking (vela/lagrangian/tracking.hpp),
//     one parcel per device thread, with the step split so that a parcel
//     travels at most maxCo cell lengths per sub-step;
//   - forces: sphereDrag (coupled, implicit), gravity (explicit); Euler or
//     analytical integration of the velocity;
//   - carrier values at the parcel from the cell (`cell`) or the tet
//     (`cellPoint`, with point values from the cells) interpolation;
//   - injection: manualInjection (positions file), patchInjection (random
//     points on a patch); fixedValue, uniform or normal size distributions;
//   - walls: standardWallInteraction (rebound, stick, escape); parcels
//     reaching other patches escape.
// Everything that would change the result and is not implemented is refused
// by name.

#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/io/case.hpp"
#include "vela/lagrangian/mppic.hpp"
#include "vela/lagrangian/pair_collision.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/lagrangian/reacting_settings.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::lagrangian {

// Per-patch behaviour when a parcel hits a boundary face.
// The patch interaction model handles a patch (`handled`) with `kind`
// 0 escape (deleted), 1 stick, 2 rebound, 3 none; otherwise (or with none)
// the default applies: a wall keeps the parcel on the face, a constraint
// patch is refused when hit, any other patch deletes it.
struct PatchRule {
    int kind = 3;
    scalar e = 1, mu = 0;
    int wall = 0;        // wallPolyPatch
    int constraint = 0;  // symmetry, wedge, cyclic
    int transfer = 0;    // 1: processor patch (the parcel moves to the neighbouring processor)
    int handled = 0;
    int group = -1;  // statistics entry of the interaction model
};

// A sum kept as OpenFOAM's cloud sub-models keep it: the total at the last
// write (or restart) plus the part accumulated since, folded at writes.
struct WriteSum {
    double base = 0, cur = 0;
    double total() const { return base + cur; }
    void fold() {
        base = total();
        cur = 0;
    }
};

// SprayParcel state (sprayFoam), kSprayFields scalars per parcel.
enum SprayField : int {
    spSigma,
    spMu,
    spD0,
    spLiquidCore,
    spKHindex,
    spY,
    spYDot,
    spTc,
    spMs,
    spInjector,
    spTMom,
    spUser,
    spPos0x,
    spPos0y,
    spPos0z,
    kSprayFields
};

// Parcel data on the host (for injection, compaction, I/O).
struct HostParcels {
    std::vector<TrackState> state;
    std::vector<Vec3> U, f, angularMomentum, torque, UCorrect;
    std::vector<scalar> d, rho, nParticle, age;
    // Thermo / reacting parcels: temperature, heat capacity, injected mass,
    // and nY mass fractions per parcel (ReactingParcel: its liquids;
    // ReactingMultiphaseParcel: the phase fractions gas, liquid, solid then
    // the liquid species). Kinematic clouds keep zeros and nY = 0.
    std::vector<scalar> T, Cp, mass0, Y;
    int nY = 0;
    // Spray parcels: nSpray (kSprayFields or 0) values per parcel.
    std::vector<scalar> spray;
    int nSpray = 0;
    std::vector<label> origId, origProc, typeId, active;
    // Collision records: kPairRecords / kWallRecords slots per parcel.
    std::vector<label> nPair, pairId, nWall;
    std::vector<Vec3> pairData, wallPRel, wallData;
    std::size_t size() const { return state.size(); }
    // Appends parcel k of `o`.
    void append(const HostParcels& o, std::size_t k);
};

// Parcel data, one entry per parcel (structure of arrays on the device).
struct ParcelArrays {
    Array<TrackState> state;
    Array<Vec3> U;
    Array<scalar> d, rho, nParticle, age;
    Array<scalar> T, Cp, mass0, Y;  // see HostParcels
    int nY = 0;
    Array<scalar> spray;  // see HostParcels
    int nSpray = 0;
    Array<label> origId, origProc, typeId, active, keep;
    // Parcels of the last move that stopped on a processor face (they
    // continue on the neighbouring processor).
    Array<label> sw;
    // Patch interaction of the last move: 0 none, else 1 + 2*group + k with
    // k = 0 escape, 1 stick (interaction model statistics entry `group`);
    // sysEscape: hits of non-wall, non-constraint patches (OpenFOAM counts
    // each as an escaped parcel, whatever the interaction model does).
    Array<label> fate, sysEscape;
    // Momentum sources of the last move (coupled clouds): kSourceSlots per
    // parcel, in the order of its sub-steps (cell, np*dUTrans, np*Spu).
    Array<label> srcN, srcCell;
    Array<Vec3> srcU;
    Array<scalar> srcSp;
    // Coupled thermo / reacting parcels, per slot: the sensible enthalpy
    // (hsTrans, J) and its implicit coefficient (hsCoeff, J/K), and the
    // mass given to the carrier per gas and liquid component (srcM, nSrcM
    // per slot, kg).
    Array<scalar> srcH, srcHc, srcM;
    int nSrcM = 0;
    // CollidingParcel: collision force, angular momentum and torque, and the
    // collision records (pair: other origId and tangential overlap; wall:
    // relative position and tangential overlap).
    Array<Vec3> f, angularMomentum, torque;
    Array<Vec3> UCorrect;  // MPPICParcel velocity correction
    Array<label> nPair, pairId, nWall;
    Array<Vec3> pairData, wallPRel, wallData;
    label size() const { return state.size(); }
    HostParcels download() const;
    void upload(const HostParcels& h);  // keep = 1
    // Appends the parcels k of o with keepHost[k] != 0, in order, on the
    // device (as download, HostParcels::append and upload; keep = 1).
    void appendKept(const ParcelArrays& o, const std::vector<label>& keepHost);
};

// A Function1 of time as the injection models read it: constant, or a
// table with linear interpolation, clamped at its ends (OpenFOAM's
// TableBase value and linearInterpolationWeights integration).
// A double-precision vector (injection geometry on the host).
struct D3v {
    double x = 0, y = 0, z = 0;
};

struct TimeFunction {
    bool table = false;
    double c = 0;
    std::vector<double> x, y;
    double value(double t) const;
    double integrate(double t1, double t2) const;
    // OpenFOAM 13's Table::integral (linearInterpolationWeights with clamp
    // bounds: the weights gathered per sample, then summed in order).
    double integrate13(double t1, double t2) const;
};

// Momentum-source slots per parcel and move (sub-steps of a coupled
// parcel's track).
constexpr int kSourceSlots = 32;
// Coupled reacting parcels: at most this many gas + liquid components give
// mass to the carrier.
constexpr int kMaxSrcM = 16;

class KinematicCloud {
public:
    // `phase`: the carrier fields are rho.<phase>, U.<phase> and mu.<phase>
    // (DPMFoam's continuous phase), as the interpolationSchemes name them.
    // mppic: an MPPIC cloud (MPPICFoam's basicKinematicMPPICCloud: no
    // collision model, packing/damping/isotropy corrections after the move).
    // kind: a thermo / reacting cloud (ReactingCloud, ReactingMultiphaseCloud)
    // also reads the carrier's constant/thermophysicalProperties (liquids).
    // spray: a SprayCloud (sprayFoam's basicSprayCloud; kind reacting).
    KinematicCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const Vec3& g, std::ostream& log,
                   const std::string& phase = "", bool mppic = false, CloudKind kind = CloudKind::kinematic,
                   bool spray = false);
    CloudKind kind() const { return reacting_.kind; }
    const ReactingSettings& reactingSettings() const { return reacting_; }
    ReactingSettings& reactingSettings() { return reacting_; }
    ~KinematicCloud();

    const std::string& name() const { return name_; }
    // Carrier fields (cell values, OpenFOAM numbering). U point values are
    // needed for cellPoint interpolation (set with setPointValues).
    // Ub: U on the boundary faces (the wall velocity of collision models).
    void setCarrier(const Array<scalar>* rho, const Array<Vec3>* U, const Array<scalar>* mu,
                    const Array<Vec3>* Ub = nullptr) {
        rho_ = rho;
        U_ = U;
        mu_ = mu;
        Ub_ = Ub;
    }
    bool needsPointValues(const std::string& field) const;
    // Thermo / reacting clouds: the carrier temperature, heat capacity,
    // thermal conductivity and pressure (cell values), and the carrier
    // species (names, per-specie properties, cell mass fractions). The
    // arrays must outlive the cloud's evolve calls.
    // The carrier mass fraction fields as they are now (call before each
    // evolve).
    void setCarrierY(const std::vector<const Array<scalar>*>& Y) { carrierYFields_ = Y; }
    void setThermoCarrier(const Array<scalar>* T, const Array<scalar>* Cp, const Array<scalar>* kappa,
                          const Array<scalar>* p, const std::vector<std::string>& species,
                          const std::vector<thermo::ThermoProperties>& speciesProps,
                          const std::vector<const Array<scalar>*>& Y);
    // Total mass transferred by phase change (ReactingCloud info).
    double phaseChangeMass() const { return phaseChangeMass_.total(); }
    // The carrier volume fraction the drag force reads (ErgunWenYuDrag
    // etc.: their alphac; empty if none) and its cell values.
    const std::string& alphacName() const { return alphacName_; }
    void setAlphac(const Array<scalar>* alphac) { alphac_ = alphac; }
    // The carrier velocity the collision model takes the wall velocity from
    // (pairCollisionCoeffs U; empty without collisions).
    std::string collisionUName() const;
    void setPointValues(const Array<scalar>* rhoP, const Array<Vec3>* UP, const Array<scalar>* muP) {
        rhoP_ = rhoP;
        UP_ = UP;
        muP_ = muP;
    }
    // OpenFOAM v2412's basicKinematicCloud (kinematicParcelFoam): no
    // collision fields, and UCorrect written with the parcels.
    void setV2412BasicCloud() {
        colliding_ = false;
        writeUCorrect_ = true;
    }
    // KinematicCloud::evolve for the time step ending at `time`.
    void evolve(double time, double deltaT);
    // Reads the cloud of time directory `timeDir` (lagrangian/<name>/ and
    // uniform/lagrangian/<name>/), if it has one.
    void readRestart(const std::string& timeDir);
    // The uniform/lagrangian state (particle count, sub-model state).
    void readRestartState(const std::string& timeDir);
    // Writes lagrangian/<name>/ in time directory `dir`.
    void write(const std::string& dir, int precision) const;
    label size() const { return parcels_.size(); }
    // The parcel fields as v1912's writeObjects registers them, with the
    // Cartesian positions (dataCloud, vtkCloud).
    struct Objects {
        std::vector<Vec3> positions;
        std::vector<std::pair<std::string, std::vector<label>>> labels;
        std::vector<std::pair<std::string, std::vector<double>>> scalars;
        std::vector<std::pair<std::string, std::vector<Vec3>>> vectors;
    };
    Objects objects() const;
    // Parcel count, mass in system, Dmax, D10 and D32 (cloudInfo).
    struct Summary {
        label nParcels = 0;
        double mass = 0, Dmax = 0, D10 = 0, D32 = 0;
    };
    Summary summary() const;

    // Two-way coupling (solution coupled): the momentum the parcels gave the
    // carrier over the last evolve (UTrans, kg m/s) and its implicit
    // coefficient (UCoeff, kg), per cell, and how the carrier takes them
    // (sourceTerms schemes U: semi-implicit, relaxation coefficient).
    bool coupled() const { return coupled_; }
    bool semiImplicitU() const { return semiImplicitU_; }
    const Array<Vec3>& UTrans() const { return UTrans_; }
    const Array<scalar>& UCoeff() const { return UCoeff_; }
    // Coupled thermo / reacting clouds: the sensible enthalpy (hsTrans, J)
    // and its coefficient (hsCoeff, J/K), and the mass per carrier specie
    // (rhoTrans, kg; specie i at i*nCells), over the last evolve.
    const Array<scalar>& hsTrans() const { return hsTrans_; }
    const Array<scalar>& hsCoeff() const { return hsCoeff_; }
    const Array<scalar>& rhoTrans() const { return rhoTrans_; }
    bool semiImplicitH() const { return semiImplicitH_; }
    bool semiImplicitRho() const { return semiImplicitRho_; }
    bool semiImplicitYi() const { return semiImplicitYi_; }
    // Volume fraction of the parcels per cell (KinematicCloud::theta), cell
    // volumes V.
    void theta(const Array<scalar>& V, Array<scalar>& out) const;
    // constantProperties alphaMax (DPMFoam's alphacMin = 1 - alphaMax).
    scalar alphaMax() const { return alphaMax_; }
    // An MPPIC cloud with the implicit packing model needs the solver's
    // volume-fraction equation (mppic.hpp).
    bool implicitPacking() const { return mppic_ && mppic_->implicitPacking(); }
    void setImplicitPackingSolver(ImplicitPackingSolver s) {
        if (mppic_) mppic_->setImplicitPackingSolver(std::move(s));
    }

    // Moves every parcel (KinematicParcel::move); public for nvcc lambdas.
    // correct: MPPICParcel's tpCorrectTrack (forces off, the parcels move
    // with UCorrect, which is then added to their velocity).
    // trackTimes: each parcel's own track time (injected parcels), instead
    // of trackTime.
    void move(ParcelArrays& p, scalar trackTime, bool injection, bool correct = false,
              const Array<scalar>* trackTimes = nullptr);
    // Steps of evolve; public because they hold device lambdas (nvcc).
    void inject(double time, double deltaT);
    void halfStep(scalar dt);
    void linearTrack(scalar dt, bool correct = false);
    // Cloud::move in a decomposed run: the parcels that stopped on a
    // processor face go to the neighbouring processor (appended there in
    // neighbour order) and move on, until no parcel changes processor.
    // Collective.
    void transferParcels(scalar dt, bool correct);
    void accumulateSources(const ParcelArrays& p);
    // SprayCloud::penetration.
    double penetration(double fraction) const;
    void resetThermoSources();

private:
    void readProperties();
    // Thermo properties of the new parcel k of h (setParcelThermoProperties
    // and checkParcelProperties of the thermo / reacting clouds).
    void setParcelThermo(HostParcels& h, std::size_t k) const;
    struct SprayLiquid {
        double Cp, rho, sigma, mu;
    };
    SprayLiquid sprayLiquid(double pc, double T) const;
    void mppicMotion(scalar dt);
    void info() const;
    std::vector<Vec3> cartesianPositions(const std::vector<TrackState>& st) const;

    std::string name_, phase_;
    ReactingSettings reacting_;
    // Thermo carrier (setThermoCarrier).
    const Array<scalar>*Tc_ = nullptr, *Cpc_ = nullptr, *kappac_ = nullptr, *pc_ = nullptr;
    Array<thermo::ThermoProperties> carrierProps_;
    Array<const scalar*> carrierY_;
    // The carrier mass fraction fields (setCarrierY each step: the solver
    // may replace them); the device pointer table is rebuilt when their
    // storage changes.
    std::vector<const Array<scalar>*> carrierYFields_;
    std::vector<const scalar*> carrierYPtrs_;
    int nCarrier_ = 0;
    Array<thermo::LiquidMixtureView> liquidView_;
    Array<scalar> parcelPhaseChange_;  // per parcel, last move
    // PhaseChangeModel mass: the value of the last write (base) + since.
    mutable WriteSum phaseChangeMass_;
    const io::Case& case_;
    const TrackMesh& mesh_;
    Vec3 g_;
    std::ostream& log_;

    // solution
    bool active_ = true, transient_ = true;
    // An OpenFOAM Foundation (v11+) cloud (a `type` entry): its injection
    // (InjectionModel::inject of OpenFOAM 13: parcels start at their step
    // fraction without an injection move, deferred parcels and mass,
    // uniformParcelSize numbers of particles).
    bool foundation_ = false;
    // Foundation: the cloud's generator (seed 0) and the standard normal
    // generator taken from it at construction.
    Random13 rnd13_, stdNormal13_;

    bool coupled_ = false, semiImplicitU_ = true;
    double sourceCoeffU_ = 1;
    Array<Vec3> UTrans_;
    Array<scalar> UCoeff_;
    Array<scalar> hsTrans_, hsCoeff_, rhoTrans_;
    bool semiImplicitH_ = false, semiImplicitRho_ = false, semiImplicitYi_ = false;
    double sourceCoeffH_ = 1, sourceCoeffRho_ = 1;
    std::vector<std::string> carrierNames_;
    Array<int> srcMGid_;  // carrier specie of each srcM component
    Array<label> srcOffsets_, srcList_, srcFill_, srcTot_;
    scalar alphaMax_ = 1;
    bool colliding_ = true;       // a CollidingCloud (basicKinematicCollidingCloud)
    bool writeUCorrect_ = false;  // v2412 KinematicParcel writes UCorrect
    bool mppicCloud_ = false;
    std::unique_ptr<MPPIC> mppic_;
    std::unique_ptr<PairCollision> collision_;
    const Array<Vec3>* Ub_ = nullptr;
    scalar maxCo_ = 1;
    int interpRho_ = 0, interpU_ = 0, interpMu_ = 0;  // 0 cell, 1 cellPoint
    int integration_ = 0;                             // 0 Euler, 1 analytical
    // constantProperties
    scalar rho0_ = 0, rhoMin_ = scalar(1e-15);
    label parcelTypeId_ = -1;
    // forces
    int dragModel_ = 0;  // 0 none, 1 sphereDrag, 2 ErgunWenYuDrag, 3 WenYuDrag, 4 PlessisMasliyahDrag
    bool gravity_ = false;
    std::string alphacName_;  // the dense drag models' carrier volume fraction
    const Array<scalar>* alphac_ = nullptr;
    // patches
    // standardWallInteraction or localInteraction (statistics per entry of
    // groupNames_: every patch, or the localInteraction patch list), or empty
    std::string interactionModel_;
    std::vector<PatchRule> rulesHost_;
    Array<PatchRule> rules_;
    std::vector<std::string> groupNames_;
    mutable std::vector<WriteSum> stickMass_, escapeMass_;
    std::vector<label> stickN_, escapeN_;
    // Decomposed runs: this processor's patch interaction counts since the
    // last info() (summed over the processors there).
    struct PendingFates {
        label escapedParcels = 0;
        double escapedMass = 0;
        std::vector<label> escapeN, stickN;
        std::vector<double> escapeMass, stickMass;
    };
    mutable PendingFates pendingFates_;
    void reduceFates() const;

    // Injection models (InjectionModelList), in dictionary order.
    struct Injector {
        std::string name;
        int type = 0;  // 0 manualInjection, 1 patchInjection, 2 coneNozzleInjection, 3 coneInjection (OF13),
                       // 4 injectedParticleInjection
        double SOI = 0, time0 = 0, timeStep0 = 0, massTotal = 0, volumeTotal = 0, delayedVolume = 0;
        double nParticleFixed = 1, minParticlesPerParcel = 1;
        int parcelBasis = 2;  // 0 mass, 1 number, 2 fixed
        label injectorId = -1;
        Vec3 U0;
        label parcelsAddedTotal = 0, nInjections = 0;
        double massInjected = 0;
        // OpenFOAM Foundation: the parcels and mass carried to the next
        // injection (nParcelsDeferred_, massDeferred_).
        double nParcelsDeferred = 0, massDeferred = 0, foundationMass = 0;
        // Foundation: the size distribution (its own generator), and
        // patchInjection's constant mass flow rate and cumulative face and
        // face-triangle areas (patchInjectionBase::topoChange).
        std::shared_ptr<Distribution13> dist13;
        double massFlowRate13 = 0;
        label patchStart13 = 0;
        std::vector<double> sumFaceArea13;
        std::vector<std::vector<double>> sumFaceTriArea13;
        // sizeDistribution: 0 fixedValue, 2 uniform (min, max), 1 normal (expectation, variance
        // (the standard deviation, as OpenFOAM uses it), min, max), 3 RosinRammler (min, max, d, n)
        int sizeDist = 0;
        double dValue = 0, expectation = 0, variance = 0, minValue = 0, maxValue = 0, rrD = 0, rrN = 0;
        // coneNozzleInjection: injectionMethod point (0) or disc (1), flowType
        // constantVelocity (0) or flowRateAndDischarge (1), the nozzle, its
        // direction and two tangents (drawn at construction), the cell of a
        // point injector.
        int injectionMethod = 0, flowType = 0;
        double outerDiameter = 0, innerDiameter = 0, UMag = 0;
        D3v position, direction, tanVec1, tanVec2;
        label injectorCell = -1;
        TimeFunction flowRateProfile, Cd, thetaInner, thetaOuter;
        // OpenFOAM 13 coneInjection: Umag, parcelsPerSecond and the mass
        // flow rate (mScale13 * massFlowRate13(t)) as Function1s of the time
        // since SOI.
        TimeFunction Umag13, pps13, massFlowRate13f;
        double mScale13 = 1;
        // manualInjection: positions, their cells and diameters
        std::vector<Vec3> positions;
        std::vector<label> cells;
        std::vector<double> diameters;
        // patchInjection: patchInjectionBase's triangulated patch, a
        // constant flowRateProfile
        double duration = 0, parcelsPerSecond = 0, flowRate = 1, patchArea = 0;
        std::vector<label> triPts, triToFace, cellOwners;
        std::vector<double> triCumulative;
        std::vector<Vec3> patchNormal;
        // Decomposed runs: cumulative triangle areas of the processors
        // (sumTriMagSf: 0, then up to and including each rank).
        std::vector<double> sumTriProc;
        // injectedParticleInjection: the particles of an injectedParticle
        // cloud sorted by their start of injection (relative to the first;
        // positions, cells and diameters above), their velocities and
        // volumes (d^3 pi/16, as v1912), the last particle injected.
        std::vector<double> ipTime, ipVolume;
        std::vector<Vec3> ipU;
        label ipCurrent = -1;
        // injectedParticleDistributionInjection: one injector per tag of
        // the cloud (with more than one particle over a time span): its
        // start/end of injection, volume flow rate, resampled positions and
        // velocities and the general size distribution of its diameters
        // (bin edges, normalised pdf, cumulative integral).
        struct Tagged {
            double start = 0, end = 0, flowRate = 0;
            std::vector<Vec3> positions, U;
            std::vector<double> x, y, integral;
        };
        std::vector<Tagged> tagged;
        double parcelsPerInjector = 0;
        label resampleSize = 100, nParcelsInjected = 0, nParcelsInjected0 = 0;
        std::size_t taggedCurrent = 0, sampleCurrent = 0;
    };
    void readInjector(const std::string& rel, const std::string& key, const io::Dictionary& d);
    void readFoundationCone(Injector& in, const std::string& rel, const io::Dictionary& d);
    // patchInjectionBase::setPositionAndCell of OpenFOAM 13.
    TrackState foundationPatchPosition(const Injector& in);
    void readFoundationPatchInjection(Injector& in, const std::string& rel, const std::string& key,
                                      const io::Dictionary& d);
    void readConeNozzle(Injector& in, const std::string& rel, const io::Dictionary& d);
    // An injectedParticle cloud (extractEulerianParticles output) of the
    // start time: positions, start of injection, diameters, velocities
    // (x y z per particle) and, when asked for, the tags.
    struct InjectedCloud {
        std::vector<Vec3> P;
        std::vector<double> soi, d, U;
        std::vector<label> tag;
    };
    InjectedCloud readInjectedCloud(const std::string& rel, const std::string& injector, const std::string& cloud,
                                    bool tags);
    void readInjectedParticles(Injector& in, const std::string& rel, const io::Dictionary& d);
    void readInjectedParticleDistribution(Injector& in, const std::string& rel, const io::Dictionary& d);
    // InjectedParticleDistributionInjection::parcelsToInject/volumeToInject.
    static label taggedParcelsToInject(Injector& in, double t0, double t1);
    static double taggedVolumeToInject(const Injector& in, double t0, double t1);
    // InjectionModel::findCellAtPosition (-1: not found).
    label findCellAtPosition(Vec3& p) const;
    double sampleSize(const Injector& in);
    std::vector<Injector> injectors_;
    // The cloud's random numbers (KinematicCloud::rndGen, seed 0): the
    // injection and MPPIC isotropy models draw from it.
    CloudRandom rnd_;
    // Random::globalSample01: drawn by the master, the same on all
    // processors (collective in a decomposed run).
    double globalSample01();
    // InjectionModel::findCellAtPosition in a decomposed run: the highest
    // rank that finds the cell owns the position (-1 on the others); the
    // nearest-cell retry for positions no processor finds. Collective.
    std::vector<label> findOwnedCells(std::vector<Vec3>& positions) const;
    std::vector<parallel::ProcessorPatch> procPatches_;
    // solution cellValueSourceCorrection: the carrier velocity a parcel sees
    // includes the momentum the parcels before it gave the cell, so the
    // parcels move one after the other (in order, one device thread).
    bool cellValueSourceCorrection_ = false;
    Array<scalar> cellV_;
    label escapedParcels_ = 0;  // through non-wall patches
    mutable WriteSum escapedMass_;
    label nextOrigId_ = 0;

    ParcelArrays parcels_;
    const Array<scalar>* rho_ = nullptr;
    const Array<Vec3>* U_ = nullptr;
    const Array<scalar>* mu_ = nullptr;
    const Array<scalar>* rhoP_ = nullptr;
    const Array<Vec3>* UP_ = nullptr;
    const Array<scalar>* muP_ = nullptr;
    Array<label> failed_;
};

}  // namespace vela::lagrangian
