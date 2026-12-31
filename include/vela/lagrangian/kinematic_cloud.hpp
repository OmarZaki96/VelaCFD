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

#include <array>
#include <memory>
#include <ostream>
#include <string>
#include <unordered_map>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/io/case.hpp"
#include "vela/lagrangian/mppic.hpp"
#include "vela/lagrangian/pair_collision.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/lagrangian/reacting_settings.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::parallel {
struct DecomposedNcc;
}

namespace vela::lagrangian {

// Per-patch behaviour when a parcel hits a boundary face.
// The patch interaction model handles a patch (`handled`) with `kind`
// 0 escape (deleted), 1 stick, 2 rebound, 3 none; otherwise (or with none)
// the default applies: a wall keeps the parcel on the face, a constraint
// patch is refused when hit, any other patch deletes it.
struct PatchRule {
    int kind = 3;
    scalar e = 1, mu = 0;
    scalar urMax = 0;    // v2412 UrMax: a rebound slower than it, relative to a moving wall, removes the parcel
    int wall = 0;        // wallPolyPatch
    int constraint = 0;  // symmetry, wedge, cyclic
    int symmetry = 0;    // symmetry, symmetryPlane: particle::hitSymmetryPatch
    int transfer = 0;    // 1: processor patch (the parcel moves to the neighbouring processor)
    int handled = 0;
    int group = -1;   // statistics entry of the interaction model
    int recycle = 0;  // RecycleInteraction: 1 + the recyclePatches entry this patch is the outlet of
};

// A sum kept as OpenFOAM's cloud sub-models keep it: the total at the last
// write (or restart) plus the part accumulated since, folded at writes.
struct WriteSum {
    double base = 0, cur = 0;
    // Decomposed runs: base + the sum of every processor's cur, set by
    // reduce() (v1912 returnReduce(dMass_) in the sub-model's info).
    double global = 0;
    bool reduced = false;
    double total() const { return reduced ? global : base + cur; }
    void reduce(double curSum) {
        global = base + curSum;
        reduced = true;
    }
    void fold() {
        base = total();
        cur = 0;
        reduced = false;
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

// A parcel's state when it hits a boundary face (the patchPostProcessing
// cloud function samples it there, before the patch interaction).
struct PostHit {
    TrackState s;
    Vec3 U, UTurb;
    scalar d, rho, nParticle, age, tTurb, T, Cp;
    label active, canCombust, patch, parcel;
};

// patchPostProcessing: the first maxStoredParcels parcels hitting each of
// its patches between writes, written to
// postProcessing/lagrangian/<cloud>/<name>/<time>/<patch>.post.
struct PatchPostProcessingFn {
    std::string name;
    std::vector<label> patches;  // boundary order
    label maxStored = 0;
    std::vector<std::pair<bool, std::string>> fields;  // (regex, word); empty: all
    std::string header;                                // set by the first hit of any patch
    std::vector<std::vector<double>> times;
    std::vector<std::vector<std::string>> data;
    // v2412 particlePostProcessing: the same records (with UCorrect) in
    // <patch>.dat, the header written by writeFile, time and record
    // separated by a tab.
    bool v2412 = false;
};

// particleTracks: a copy of the parcel at every trackInterval-th face it
// crosses (counted per origId over the run, at most maxSamples each),
// written as the cloud <cloud>Tracks at write times.
struct ParticleTracksFn {
    std::string name;
    label interval = 1, maxSamples = 0;
    bool resetOnWrite = true;
    std::unordered_map<long long, label> count;  // by pairKey(origProc, origId)
    std::vector<PostHit> samples;
    std::vector<label> origId, origProc, typeId;
    std::vector<scalar> mass0, Y;  // Y: nY per sample
};

// facePostProcessing: the mass of the parcels crossing each face of its
// faceZones, written at write times to
// postProcessing/lagrangian/<cloud>/<name>/<start time>/facePostProcessing_<zone>.dat
// (totals) and, with a surfaceFormat, <time>/<zone>.vtp (per face).
struct FacePostProcessingFn {
    struct Zone {
        std::string name;
        std::vector<label> faces;
        std::unordered_map<label, label> index;  // mesh face -> first position in faces
        std::vector<double> mass, massTotal, massFlowRate;
        std::vector<Vec3> points;  // the zone patch's local points and faces (vtp)
        std::vector<label> conn, offsets;
        std::string file;  // the .dat file (log yes)
    };
    std::string name, surfaceFormat;
    bool resetOnWrite = false, log = false, ascii = false;
    int precision = 6;
    double totalTime = 0, timeOld = 0;
    std::vector<Zone> zones;
};

// ParticleCollector: polygons (mode polygon / polygonWithNormal) or
// concentric circle sectors (concentricCircle) that sum the mass of the
// parcels whose tracking sub-steps cross them.
struct ParticleCollectorFn {
    std::string name, surfaceFormat;
    int mode = 0;  // 0 polygon, 1 concentric circles
    label parcelType = -1;
    bool resetOnWrite = false, log = false, negate = false, ascii = false;
    int precision = 6;
    std::vector<Vec3> points, normal;  // normal: per polygon (circles: one)
    std::vector<std::vector<label>> faces;
    std::vector<double> area, radius;
    label nSector = 0;
    Vec3 origin{}, e1{}, e2{}, e3{};  // the cylindrical system's axes
    std::vector<double> mass, massTotal, massFlowRate;
    // The cloud's outputProperties entries (cloudFunctionObject/<name>):
    // stored through text at writePrecision, as OpenFOAM's dictionary.
    std::vector<double> propTotal, propRate;
    bool hasProps = false;
    double totalTime = 0, timeOld = 0;
    std::string file;
};

// A tracking sub-step that may cross a ParticleCollector plane.
struct CollectHit {
    Vec3 p0, p1, U;
    scalar m;  // nParticle*mass
    label typeId;
};

// A tracking sub-step that ends in a particleZoneInfo cellZone (bit k of
// mask: the k-th particleZoneInfo function's zone).
struct ZoneHit {
    Vec3 position;
    scalar dt, d, mass;
    label origId, origProc;
    unsigned mask;
};

// Parcel data on the host (for injection, compaction, I/O).
struct HostParcels {
    std::vector<TrackState> state;
    std::vector<Vec3> U, f, angularMomentum, torque, UCorrect;
    std::vector<scalar> d, rho, nParticle, age;
    // Turbulent dispersion: the velocity fluctuation and its age.
    std::vector<Vec3> UTurb;
    std::vector<scalar> tTurb;
    // Thermo / reacting parcels: temperature, heat capacity, injected mass,
    // and nY mass fractions per parcel (ReactingParcel: its liquids;
    // ReactingMultiphaseParcel: the phase fractions gas, liquid, solid then
    // the liquid species). Kinematic clouds keep zeros and nY = 0.
    std::vector<scalar> T, Cp, mass0, Y;
    int nY = 0;
    // ReactingMultiphaseParcel canCombust (0 not yet, 1 burning, -1 never).
    std::vector<label> canCombust;
    // Spray parcels: nSpray (kSprayFields or 0) values per parcel.
    std::vector<scalar> spray;
    int nSpray = 0;
    std::vector<label> origId, origProc, typeId, active;
    // Collision records: kPairRecords / kWallRecords slots per parcel.
    // pairId: the other parcel's (origProc << 32 | origId), see pairKey.
    std::vector<label> nPair, nWall;
    std::vector<long long> pairId;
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
    Array<Vec3> UTurb;  // see HostParcels
    Array<scalar> tTurb;
    Array<scalar> T, Cp, mass0, Y;  // see HostParcels
    int nY = 0;
    Array<label> canCombust;  // see HostParcels
    Array<scalar> spray;      // see HostParcels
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
    Array<label> nPair, nWall;
    Array<long long> pairId;
    Array<Vec3> pairData, wallPRel, wallData;
    label size() const { return state.size(); }
    HostParcels download() const;
    void upload(const HostParcels& h);  // keep = 1
    // A device copy of the records download() returns, and taking such a
    // copy back (as upload of a download: keep = 1); no host round trip.
    ParcelArrays copyRecords() const;
    void setRecords(ParcelArrays&& o);
    // Appends the parcels k of o with keepHost[k] != 0, in order, on the
    // device (as download, HostParcels::append and upload; keep = 1).
    void appendKept(const ParcelArrays& o, const std::vector<label>& keepHost);
    void keepOnly(const std::vector<label>& keepHost);  // drops the others, in order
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

// A cloud function recorded more hits for one parcel in one move than its
// per-parcel slots hold (kind: 0 patchPostProcessing, 1 particleTracks,
// 2 particleErosion/patchCollisionDensity, 3 particleCollector). Steady
// clouds grow the slots to `need` and evolve again.
struct SlotOverflow : std::runtime_error {
    int kind;
    long long need;
    SlotOverflow(const std::string& what, int k, long long n) : std::runtime_error(what), kind(k), need(n) {}
};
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
    // thermoPhase: the carrier is that phase of a two-phase mixture
    // (OpenFOAM 13 VoFClouds): its thermo is physicalProperties.<phase> and
    // its rho, mu, T, Cp and kappa are named <field>.<phase>.
    KinematicCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const Vec3& g, std::ostream& log,
                   const std::string& phase = "", bool mppic = false, CloudKind kind = CloudKind::kinematic,
                   bool spray = false, const std::string& muName = "", bool colliding = true,
                   const std::string& thermoPhase = "");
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
    // KinematicCloud::patchData's wall velocity: per boundary face, the
    // carrier velocity's boundary value now and whether its condition fixes
    // the value (fixesValue). A particle rebounding from a wall face that
    // fixes U moves relative to Uw0 + f (Uw1 - Uw0) tangentially (f the
    // particle's time fraction), plus the wall's own motion on a moving
    // mesh. lazyOld: U.oldTime() only exists once the first such wall hit
    // asked for it (Uw0 = Uw1 in that step), as in a solver that never
    // otherwise uses U's old time level; else Uw0 is the previous call's
    // Uw1. deltaT: the time step (the mesh motion's velocity).
    void setWallVelocity(const std::vector<Vec3>& Uw1, const std::vector<char>& fixesValue, bool lazyOld);
    // The same from the device values (public: device lambdas).
    void setWallVelocity(const Array<Vec3>& Uw1, const std::vector<char>& fixesValue, bool lazyOld);
    void setMeshDeltaT(double deltaT) { meshDeltaT_ = deltaT; }
    // ThermoSurfaceFilm (subModels surfaceFilmModel thermoSurfaceFilm):
    // parcels hitting the wall patch a surface film covers are absorbed
    // into the film, bounce, or splash (splashBai). The solver names the
    // film's primary patch once, and before each evolve
    // gives the film thickness and the carrier velocity on its faces (patch
    // order; the thickness as the film's last step left it, as
    // SurfaceFilmModel::inject caches it). The absorbed parcels' sources
    // (mass, tangential momentum, impingement pressure, energy, per patch
    // face, in OpenFOAM's order) are taken after the evolve.
    bool surfaceFilmModel() const { return film_.interaction >= 0; }
    // kinematicSurfaceFilm: the film is a finite-area film (velocityFilmShell).
    bool areaSurfaceFilm() const { return film_.interaction >= 0 && film_.areaFilm; }
    // thermoSurfaceFilm on a finite-area film (v2412 velocityFilmShell
    // wall, no film region): the solver found the film.
    void useAreaFilm();
    // v2412 injection forms (coneInjection's injector shuffle): set by
    // solvers that only exist in v2412, or for v2412-only boundary
    // conditions (velocityFilmShell films).
    void setV2412Injection() { v2412Injection_ = true; }
    // particleDose: the carrier fields it reads (GName), one per function;
    // the solver gives their cell values before each evolve.
    const std::vector<std::string>& doseFieldNames() const { return doseG_; }
    void setDoseFields(std::vector<std::vector<double>> G) { doseFields_ = std::move(G); }
    // Several patches: their faces numbered on in the order given (the
    // per-face lists and FilmHit::patchFace use that numbering).
    void attachFilm(const std::vector<std::string>& patchNames);
    bool filmAttached() const { return film_.patch >= 0; }
    void setFilmState(const std::vector<scalar>& delta, const std::vector<Vec3>& Uw);
    struct FilmHit {
        label patchFace;
        double mass, pressure, energy;
        Vec3 momentum;
    };
    std::vector<FilmHit> takeFilmHits() { return std::move(filmHits_); }
    // SurfaceFilmModel::inject: the parcels the film's injection models
    // (curvatureSeparation, drippingInjection) eject, per patch face (patch
    // order; d <= 0: none), from the film's last step. Created before the
    // injectors' parcels in the next evolve.
    struct FilmEject {
        double mass = 0, d = 0, rho = 0, T = 0, Cp = 0;
        Vec3 U{};
    };
    void setFilmEjection(std::vector<FilmEject> e) { filmEject_ = std::move(e); }
    // pairCollision is active (a colliding cloud with a pair collision model).
    bool pairCollisions() const { return collision_ != nullptr; }
    bool needsPointValues(const std::string& field) const;
    // OpenFOAM 13 cloud-function fields after the last evolve, for function
    // objects: <cloud>:alpha (volumeFraction, cell values) and
    // <cloud>:<numberFlux|volumeFlux|massFlux> (PolyMesh face values).
    // False when the cloud has no such function (or nothing yet).
    bool cloudFunctionCells(const std::string& fieldName, std::vector<double>& cells) const;
    bool cloudFunctionFaces(const std::string& fieldName, std::vector<double>& faces) const;
    // The same on the device: cells = nCells values; faces[k] = the value of
    // PolyMesh face polyFace[k] (faces sized to polyFace).
    bool cloudFunctionCells(const std::string& fieldName, Array<scalar>& cells) const;
    bool cloudFunctionFaces(const std::string& fieldName, const Array<label>& polyFace, Array<scalar>& faces) const;
    std::vector<std::string> cloudFunctionFaceFields() const;
    std::vector<std::string> cloudFunctionCellFields() const;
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
    // Cloud radiation (ThermoCloud, subModels radiation on): the incident
    // radiation G (cell values) the parcels absorb and the Stefan-Boltzmann
    // constant; radAreaP (m2 s), radT4 (K4 s) and radAreaPT4 (m2 K4 s)
    // summed over the parcels' sub-steps of the last evolve.
    bool radiation() const { return reacting_.radiation; }
    void setRadiation(const Array<scalar>* G, double sigma) {
        G_ = G;
        sigma_ = sigma;
    }
    const Array<scalar>& radAreaP() const { return radAreaP_; }
    const Array<scalar>& radT4() const { return radT4_; }
    const Array<scalar>& radAreaPT4() const { return radAreaPT4_; }
    void resetRadiationSources();
    // Shares this cloud's particle counter (origId source) with other, as
    // OpenFOAM's static particle::particleCount_ does for all clouds.
    void shareParticleCounter(const KinematicCloud& other) { origCounter_ = other.origCounter_; }
    // As shareParticleCounter, keeping this cloud's count: OpenFOAM's one
    // global particle counter restarts at each cloud's construction (0, or
    // the stored particleCount), so after a second cloud is built the count
    // is that cloud's (OpenFOAM 13/14 manualInjection numbers its positions
    // at construction).
    void adoptParticleCounter(const KinematicCloud& other) {
        *other.origCounter_ = *origCounter_;
        origCounter_ = other.origCounter_;
    }
    // The carrier volume fraction the drag force reads (ErgunWenYuDrag
    // etc.: their alphac; empty if none) and its cell values.
    const std::string& alphacName() const { return alphacName_; }
    void setAlphac(const Array<scalar>* alphac) { alphac_ = alphac; }
    // The interface force (MPPICInterFoam's InterfaceForce): the phase
    // fraction it follows (empty: none), and grad(alpha (1 - alpha)) on the
    // cells and, with cellPoint interpolation, the points (OpenFOAM's
    // "gradAlpha", cached at the start of each evolve).
    const std::string& interfaceAlphaName() const { return interfaceAlpha_; }
    void setInterfaceGradient(const Array<Vec3>* cells, const Array<Vec3>* points) {
        gradAlphaC_ = cells;
        gradAlphaP_ = points;
    }
    // The carrier velocity field the pressureGradient, virtualMass and
    // SaffmanMeiLiftForce forces read (empty: none of them), the carrier
    // acceleration ddt(U) + U & grad(U) and the vorticity curl(U) on the
    // cells and, with cellPoint interpolation, the points, set before each
    // evolve (OpenFOAM's DUcDt and curlUcDt).
    const std::string& forceUName() const { return forceUName_; }
    bool needsDUcDt() const { return pressureGradient_ || virtualMass_; }
    bool needsCurlUc() const { return lift_; }
    void setDUcDt(Array<Vec3> cells, Array<Vec3> points) {
        DUcDtC_ = std::move(cells);
        DUcDtP_ = std::move(points);
    }
    void setCurlUc(Array<Vec3> cells, Array<Vec3> points) {
        curlUcC_ = std::move(cells);
        curlUcP_ = std::move(points);
    }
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
        v2412Injection_ = true;
    }
    // KinematicCloud::evolve for the time step ending at `time`: the cloud
    // evolves when it is active and (cloudSolution::solveThisStep) at a
    // write time or every calcFrequency time steps (timeIndex < 0: always).
    // A steady cloud (cloudSolution transient false) injects its steady
    // parcels, tracks them over maxTrackTime, relaxes its sources towards
    // those of the last evolve and then removes them again.
    void evolve(double time, double deltaT, long long timeIndex = -1, bool writeTime = false);
    bool transient() const { return transient_; }
    bool active() const { return active_; }
    // stochasticDispersionRAS: the carrier turbulence (cell values of k and
    // epsilon, as the solver's turbulence model gives them).
    // gradientDispersionRAS also needs grad(k) (cell values).
    bool dispersion() const { return dispersion_; }
    bool gradientDispersion() const { return dispersion_ && gradientDispersion_; }
    void setTurbulence(const Array<scalar>* k, const Array<scalar>* epsilon, const Array<Vec3>* gradk = nullptr) {
        kc_ = k;
        epsc_ = epsilon;
        gradkc_ = gradk;
    }
    // Reads the cloud of time directory `timeDir` (lagrangian/<name>/ and
    // uniform/lagrangian/<name>/), if it has one.
    void readRestart(const std::string& timeDir);
    // The uniform/lagrangian state (particle count, sub-model state).
    void readRestartUniform(const std::string& timeDir);
    bool exactSources() const;
    bool breakupDraws() const;
    bool sequentialMove(bool correct) const;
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
    // Mass of the parcels per cell volume (KinematicCloud::rhoEff).
    void rhoEff(const Array<scalar>& V, Array<scalar>& out) const;
    // constantProperties alphaMax (DPMFoam's alphacMin = 1 - alphaMax).
    scalar alphaMax() const { return alphaMax_; }
    // An MPPIC cloud with the implicit packing model needs the solver's
    // volume-fraction equation (mppic.hpp).
    bool implicitPacking() const { return mppic_ && mppic_->implicitPacking(); }
    // An MPPIC cloud with a packing or damping model (v1912 supports neither
    // on a moving mesh).
    bool mppicPackingOrDamping() const { return mppic_ && (mppic_->packingActive() || mppic_->dampingActive()); }
    bool mppicDamping() const { return mppic_ && mppic_->dampingActive(); }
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
    // Adds the breakup child parcels a move recorded (see move).
    void addChildren(ParcelArrays& p, scalar trackTime, bool injection, bool correct);
    // Steps of evolve; public because they hold device lambdas (nvcc).
    void inject(double time, double deltaT);
    // Places new parcels (state: their cell's centre) at pos and appends
    // them (public: it launches device lambdas).
    void appendNewParcels(HostParcels& hn, const std::vector<Vec3>& pos);
    // SurfaceFilmModel::inject (public: it launches device lambdas).
    void injectFromFilm();
    void halfStep(scalar dt);
    void linearTrack(scalar dt, bool correct = false);
    // Cloud::move in a decomposed run: the parcels that stopped on a
    // processor face go to the neighbouring processor (appended there in
    // neighbour order) and move on, until no parcel changes processor.
    // Collective.
    void transferParcels(scalar dt, bool correct);
    void accumulateSources(const ParcelArrays& p);
    // voidFraction: adds the last move's slots to theta_ (n parcels), and
    // divides theta_ by deltaT*V at the end of an evolve (public: device
    // lambdas).
    void accumulateTheta(label n);
    void finishTheta();
    // volumeFraction's alpha at the end of an evolve, the device lists of
    // the parcels of each cell, and the OpenFOAM 13 MPPIC predictor on the
    // device (public: device lambdas).
    void finishVolumeFraction();
    void parcelCellLists() const;
    void foundationMppicPredictorOnDevice(scalar dt);
    // SprayCloud::penetration.
    double penetration(double fraction) const;
    void resetThermoSources();
    void resetSources();
    // The source fields of the start time (steady restart).
    void readSources(const std::string& timeDir);
    // Steady clouds: S = S0 + coeff (S - S0) for each source field.
    void relaxSources();
    // Steady clouds: InjectionModel::injectSteadyState for every injector
    // (public: holds device lambdas).
    void injectSteady(double time);

    // OpenFOAM 13 non-conformal couples in a decomposed run: parcels whose
    // ray hits a face of another processor are sent there (null: none).
    void setNonConformalTransfer(const parallel::DecomposedNcc* ctx) { nccTransfer_ = ctx; }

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
    bool mppicV2412() const;
    void foundationMppicMotion(scalar dt);
    void info() const;
    std::vector<Vec3> cartesianPositions(const std::vector<TrackState>& st) const;

    std::string name_, phase_;
    // Name of the carrier viscosity field (interpolationSchemes key).
    std::string muName_;
    std::string thermoPhase_;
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
    // ReactingMultiphaseCloud: devolatilised and surface-reacted mass.
    Array<scalar> parcelDevol_, parcelSurface_;
    mutable WriteSum devolatilisationMass_, surfaceReactionMass_;
    const Array<scalar>* G_ = nullptr;
    double sigma_ = 0;
    Array<scalar> radAreaP_, radT4_, radAreaPT4_;
    const io::Case& case_;
    const TrackMesh& mesh_;
    Vec3 g_;
    std::ostream& log_;

    // solution
    bool active_ = true, transient_ = true;
    // Steady tracking (cloudSolution): evolve every calcFrequency
    // iterations over maxTrackTime; the sources are relaxed towards the
    // previous evolve's and the parcels removed again afterwards.
    label calcFrequency_ = 1;
    double maxTrackTime_ = 0;
    bool resetSourcesOnStartup_ = true;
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
    double sourceCoeffH_ = 1, sourceCoeffRho_ = 1, sourceCoeffRad_ = 1;
    std::vector<std::string> carrierNames_;
    std::string startDir_;  // the start time's directory (readRestart)
    Array<int> srcMGid_;    // carrier specie of each srcM component
    Array<label> srcOffsets_, srcList_, srcFill_, srcTot_;
    scalar alphaMax_ = 1;
    bool colliding_ = true;        // a CollidingCloud (basicKinematicCollidingCloud)
    bool writeUCorrect_ = false;   // v2412 KinematicParcel writes UCorrect
    bool v2412Injection_ = false;  // v2412 injection forms (coneInjection's injector shuffle)
    bool mppicCloud_ = false;
    std::unique_ptr<MPPIC> mppic_;
    std::unique_ptr<PairCollision> collision_;
    const Array<Vec3>* Ub_ = nullptr;
    scalar maxCo_ = 1;
    // OpenFOAM 13 move-collide sub-cycles: the step fraction a move ends at.
    scalar sfEnd_ = 1;
    int interpRho_ = 0, interpU_ = 0, interpMu_ = 0;  // 0 cell, 1 cellPoint
    int integration_ = 0;                             // 0 Euler, 1 analytical
    // constantProperties
    scalar rho0_ = 0, rhoMin_ = scalar(1e-15);
    // No rho0 on a reactingMultiphase cloud (v2412): compositionRho.
    bool rho0FromComposition_ = false;
    std::vector<thermo::ThermoProperties> carrierPropsHost_;
    double compositionRho(double p, double T) const;
    label parcelTypeId_ = -1;
    // forces
    int dragModel_ = 0;  // 0 none, 1 sphereDrag, 2 ErgunWenYuDrag, 3 WenYuDrag, 4 PlessisMasliyahDrag,
                         // 5 TomiyamaDrag, 6 nonSphereDrag
    bool pressureGradient_ = false, virtualMass_ = false, lift_ = false;
    scalar virtualMassC_ = 0;
    scalar nonSphere_[4] = {0, 0, 0, 0};  // nonSphereDrag a, b, c, d
    std::string forceUName_;
    int interpDUcDt_ = 0, interpCurlUc_ = 0;
    Array<Vec3> DUcDtC_, DUcDtP_, curlUcC_, curlUcP_;
    scalar tomiyamaSigma_ = 0;
    int tomiyamaContamination_ = 0;  // pure, slight, full
    bool gravity_ = false;
    // InterfaceForce: C and the phase fraction alpha; the cell (and, for
    // cellPoint, point) values of grad(alpha (1 - alpha)).
    bool interface_ = false;
    scalar interfaceC_ = 0;
    std::string interfaceAlpha_;
    int interpGradAlpha_ = 0;
    const Array<Vec3>* gradAlphaC_ = nullptr;
    const Array<Vec3>* gradAlphaP_ = nullptr;
    std::string alphacName_;  // the dense drag models' carrier volume fraction
    const Array<scalar>* alphac_ = nullptr;
    // patches
    // standardWallInteraction or localInteraction (statistics per entry of
    // groupNames_: every patch, or the localInteraction patch list), or empty
    std::string interactionModel_;
    std::vector<PatchRule> rulesHost_;
    Array<PatchRule> rules_;
    // setWallVelocity
    Array<Vec3> wallU1_, wallU0_;
    Array<char> wallFix_;
    Array<label> wallHit_;
    std::vector<char> wallFixHost_;  // wallFix_'s values
    bool wallVel_ = false, wallLazy_ = true, wallOldCreated_ = false, wallPrevSet_ = false;
    double meshDeltaT_ = 0;
    std::vector<std::string> groupNames_;
    // OpenFOAM 13/14 localInteraction: the groups are the mesh's patches
    // before the processor patches (LocalInteraction counts per patch and
    // writes per-patch lists); patches with an interaction.
    bool foundationLocal_ = false;
    std::vector<char> localActive_;
    mutable std::vector<WriteSum> stickMass_, escapeMass_;
    std::vector<label> stickN_, escapeN_;
    // Decomposed runs: this processor's patch interaction counts since the
    // last info() (summed over the processors there).
    struct PendingFates {
        label escapedParcels = 0;
        double escapedMass = 0;
        std::vector<label> escapeN, stickN;
        std::vector<double> escapeMass, stickMass;
        // recycleInteraction, per recyclePatches entry.
        std::vector<label> recycleRemovedN, recycleInjectedN;
        std::vector<double> recycleRemovedMass, recycleInjectedMass;
    };
    mutable PendingFates pendingFates_;
    void reduceFates() const;

    // Injection models (InjectionModelList), in dictionary order.
    struct Injector {
        std::string name;
        int type = 0;  // 0 manualInjection, 1 patchInjection, 2 coneNozzleInjection, 3 coneInjection (OF13),
                       // 4 injectedParticleInjection, 5 injectedParticleDistributionInjection, 6 lookup table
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
        // v2412 patchInjection velocityType: 0 fixedValue (U0), 1 patchValue
        // (the carrier's boundary value on the injection face), 2
        // zeroGradient (its value in the face's cell); the patch's first
        // boundary face.
        int velocityType = 0;
        label patchBoundaryStart = 0;
        label lastFace = -1;
        std::vector<double> sumFaceArea13;
        std::vector<double> sumProcArea13;
        std::vector<std::vector<double>> sumFaceTriArea13;
        // sizeDistribution: 0 fixedValue, 2 uniform (min, max), 1 normal (expectation, variance
        // (the standard deviation, as OpenFOAM uses it), min, max), 3 RosinRammler (min, max, d, n)
        int sizeDist = 0;  // 4 general (generalXY, generalIntegral)
        std::vector<double> generalX, generalY, generalIntegral;
        bool generalCumulative = false;  // v2412 general `cumulative`: the table is P(x)
        double dValue = 0, expectation = 0, variance = 0, minValue = 0, maxValue = 0, rrD = 0, rrN = 0;
        bool rrV2412 = false;  // RosinRammler: v2412's lambda form
        // coneNozzleInjection: injectionMethod point (0) or disc (1), flowType
        // constantVelocity (0) or flowRateAndDischarge (1), the nozzle, its
        // direction and two tangents (drawn at construction), the cell of a
        // point injector.
        int injectionMethod = 0, flowType = 0;
        double outerDiameter = 0, innerDiameter = 0, UMag = 0;
        D3v position, direction, tanVec1, tanVec2;
        label injectorCell = -1;
        // v2412: position and direction as tables of the time since SOI
        // (a moving injector), the injector velocity (pos(t) - pos(t0))/(t
        // - t0) added to each parcel, t0 the previous parcel's time
        // (written as t0 to the OutputProperties).
        bool movingPosition = false, movingDirection = false, writeT0 = false;
        TimeFunction positionF[3], directionF[3];
        double t0 = 0;
        D3v Uinjector;
        TimeFunction flowRateProfile, Cd, thetaInner, thetaOuter;
        // OpenFOAM 13 coneInjection: Umag, parcelsPerSecond and the mass
        // flow rate (mScale13 * massFlowRate13(t)) as Function1s of the time
        // since SOI.
        TimeFunction Umag13, pps13, massFlowRate13f;
        // OpenFOAM v1912 coneInjection (type 7): per injector of
        // positionAxis its position, unit axis, the two tangents and its
        // cell; Umag a function of the time since SOI. Parcel i of a step
        // leaves injector i % n.
        std::vector<D3v> conePos, coneAxis, coneTan1, coneTan2;
        // v2412 ConeInjection: injectorOrder_ (identity at construction),
        // shuffled (Random::shuffle) before each parcel's position.
        std::vector<label> coneOrder;
        std::vector<label> coneCells;
        TimeFunction coneUmag;
        double mScale13 = 1;
        // manualInjection: positions, their cells and diameters
        std::vector<Vec3> positions;
        std::vector<label> cells;
        // OpenFOAM 13: each position located once when the model is built
        // (ManualInjection::topoChange), in the mesh of that time.
        std::vector<TrackState> states13;
        std::vector<double> diameters;
        // patchInjection: patchInjectionBase's triangulated patch, a
        // constant flowRateProfile
        double duration = 0, parcelsPerSecond = 0, flowRate = 1, patchArea = 0;
        // Steady clouds: the injected mass per second.
        TimeFunction massFlowRate;
        std::vector<label> triPts, triToFace, cellOwners;
        std::vector<double> triCumulative;
        std::vector<Vec3> patchNormal;
        // <kind>LookupTableInjection (type 4): the inputFile's injectors
        // (lookupFields: 5 kinematic, 7 thermo, 8 reacting, 11
        // reactingMultiphase), their cells, randomise.
        struct LookupEntry {
            Vec3 x, U;
            double d = 0, rho = 0, mDot = 0, T = 0, Cp = 0;
            std::vector<double> Y, YGas, YLiquid, YSolid;
            label cell = -1;
        };
        std::vector<LookupEntry> lookup;
        int lookupFields = 0;
        bool randomise = false;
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
    // Injection times (SOI, duration) are in user time: crank-angle degrees
    // with an engine time (OpenFOAM's userTimeToTime).
    double userToSeconds(double t) const { return case_.userTimeScale() != 1 ? t / case_.userTimeScale() : t; }
    void readFoundationCone(Injector& in, const std::string& rel, const io::Dictionary& d);
    void readConeV1912(Injector& in, const std::string& rel, const io::Dictionary& d);
    // patchInjectionBase::setPositionAndCell of OpenFOAM 13.
    void injectSteadyFoundation(Injector& in, HostParcels& hn);
    bool foundationConePosition(const Injector& in, Vec3& p, label& cell);
    Vec3 foundationConeVelocity(const Injector& in, const Vec3& p, double t, double rhoP);
    TrackState foundationPatchPosition(const Injector& in);
    void readFoundationPatchInjection(Injector& in, const std::string& rel, const std::string& key,
                                      const io::Dictionary& d);
    void readConeNozzle(Injector& in, const std::string& rel, const io::Dictionary& d);
    void coneNozzleTangents(Injector& in);
    void readLookupTable(Injector& in, const std::string& rel, const io::Dictionary& d);
    void setLookupProperties(const Injector& in, std::size_t entry, HostParcels& h, std::size_t k) const;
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
    // patchInjectionBase::setPositionAndCell (false: the point falls in the
    // area beyond the last triangle, "another processor's").
    Vec3 randomPointInCell(label cell);
    bool patchInjectionPosition(Injector& in, Vec3& p, label& cell, bool sFirst = false, double fraction01 = -1);
    void setPatchGeometry(Injector& in, const std::string& rel, const std::string& key, const std::string& patch);
    void steadyEvolve(double time);
    // KinematicCloud::storeState / restoreState of a steady evolve: the
    // parcels, random numbers, injector, patch-interaction and phase-change
    // counters (and the sources, the relaxation's old values).
    struct SteadyState {
        HostParcels parcels;
        CloudRandom rnd;
        std::vector<Injector> injectors;
        std::vector<WriteSum> stickMass, escapeMass;
        std::vector<label> stickN, escapeN;
        label escapedParcels = 0;
        WriteSum escapedMass, phaseChangeMass, devolatilisationMass, surfaceReactionMass;
        Array<Vec3> UTrans;
        Array<scalar> UCoeff, hsTrans, hsCoeff, rhoTrans, radAreaP, radT4, radAreaPT4;
    };
    std::unique_ptr<SteadyState> steadyCopy_;
    std::vector<Injector> injectors_;
    // A new parcel's typeId: the injector's injectorID, or, in OpenFOAM 13 and
    // 14 (checkParcelProperties, typeId == -1), constantProperties/parcelTypeId.
    // v1912 and v2412 leave it -1 whatever parcelTypeId says.
    label newTypeId(const Injector& in) const {
        if (in.injectorId >= 0) return in.injectorId;
        return io::foundationDialect() ? parcelTypeId_ : label(-1);
    }
    // Injection models of the restart's OutputProperties that are no longer
    // configured: OpenFOAM keeps the restored entries and writes them back.
    struct StaleInjector {
        std::string name;
        double volumeTotal = 0, massInjected = 0, timeStep0 = 0;
        label nInjections = 0, parcelsAddedTotal = 0;
    };
    std::vector<StaleInjector> staleInjectors_;
    // The cloud's random numbers (KinematicCloud::rndGen, seed 0): the
    // injection and MPPIC isotropy models draw from it.
    CloudRandom rnd_;
    // Random::globalSample01: drawn by the master, the same on all
    // processors (collective in a decomposed run).
    double globalSample01();
    double globalScalar01_13();
    // InjectionModel::findCellAtPosition in a decomposed run: the highest
    // rank that finds the cell owns the position (-1 on the others); the
    // nearest-cell retry for positions no processor finds. Collective.
    std::vector<label> findOwnedCells(std::vector<Vec3>& positions) const;
    std::vector<parallel::ProcessorPatch> procPatches_;
    const parallel::DecomposedNcc* nccTransfer_ = nullptr;
    // solution cellValueSourceCorrection: the carrier velocity a parcel sees
    // includes the momentum the parcels before it gave the cell, so the
    // parcels move one after the other (in order, one device thread).
    bool cellValueSourceCorrection_ = false;
    bool parallelCorrection_ = false;  // VELA_PARALLEL_CELL_VALUE_CORRECTION=1
    Array<Vec3> prevUTrans_;           // its last step's sources
    Array<scalar> prevHsTrans_, prevRhoTrans_, rankFrac_;
    Array<label> rankOff_, rankList_, rankFill_, rankTot_;
    Array<scalar> cellV_;
    label escapedParcels_ = 0;  // through non-wall patches
    // MultiInteraction: the sub-models in dictionary order
    // (standardWallInteraction, recycleInteraction); each reports the
    // escaped parcels stored at the last write (escapedParcelsW_).
    bool multiInteraction_ = false;
    std::vector<std::string> multiModels_;
    mutable label escapedParcelsW_ = 0;
    mutable double escapedMassW_ = 0;
    bool infoWriteTime_ = false;
    // RecycleInteraction: per recyclePatches entry (outlet, inlet), the
    // parcels removed at the outlet this step (re-injected at postEvolve)
    // and the counters.
    struct RecyclePair {
        std::string out, in;
        Injector inlet;  // the inlet patch's patchInjectionBase
        label nRemoved = 0, nInjected = 0;
        WriteSum massRemoved, massInjected;
        // The totals at the last write's info() (OutputProperties).
        label nRemovedW = 0, nInjectedW = 0;
        double massRemovedW = 0, massInjectedW = 0;
    };
    mutable std::vector<RecyclePair> recycle_;
    double recycleFraction_ = 1;
    HostParcels recycled_;
    std::vector<int> recycledPair_;
    void recycleParcels();
    void recycleParcelsDecomposed();
    // Patch interaction writeToFile: postProcessing/lagrangian/<cloud>/
    // patchInteractionModel/<start time>/<model>.dat, a line per info().
    std::string interactionFile_;
    mutable bool interactionHeader_ = false;
    double curInfoTime_ = 0;
    mutable WriteSum escapedMass_;
    // OpenFOAM's particle counter is one static shared by every cloud of
    // a run (shareParticleCounter links the clouds).
    std::shared_ptr<label> origCounter_ = std::make_shared<label>(0);
    // OpenFOAM 13: the particle ids its injection models take to locate
    // their positions at construction (after a restart's particleCount too).
    label foundationLocateIds_ = 0;

    ParcelArrays parcels_;
    const Array<scalar>* rho_ = nullptr;
    const Array<Vec3>* U_ = nullptr;
    const Array<scalar>* mu_ = nullptr;
    const Array<scalar>* rhoP_ = nullptr;
    const Array<Vec3>* UP_ = nullptr;
    const Array<scalar>* muP_ = nullptr;
    Array<label> failed_;
    bool predicting_ = false;  // an OpenFOAM 13 MPPIC predictor move
    // OpenFOAM 13 cloud functions numberFlux/volumeFlux/massFlux (Flux:
    // the parcels' signed face crossings per unit time, <cloud>:<type>) and
    // volumeFraction (<cloud>:alpha = the cloud's alpha after the evolve).
    struct FluxFn {
        std::string type;  // numberFlux, volumeFlux or massFlux
        int kind = 0;      // 0 number, 1 volume, 2 mass
        bool write = true;
    };
    std::vector<FluxFn> fluxFns_;
    Array<scalar> fluxAcc_;  // fluxFns_.size() x nFaces (PolyMesh numbering)
    bool fluxValid_ = false;
    bool volumeFractionOn_ = false;
    Array<double> volumeFraction_;  // nCells after an evolve (device)
    // The parcels of each cell, in parcel order (device lists, refreshed by
    // parcelCellLists()), and the cell volumes on the device.
    mutable Array<label> pcOff_, pcList_, pcFill_, pcTot_;
    mutable Array<scalar> cellVDev_;
    const Array<scalar>& deviceCellVolumes() const;
    bool lastMoveRemoved_ = false;  // the last move() removed a parcel (keep 0)
    // stochasticDispersionRAS (dispersionModel).
    bool dispersion_ = false;
    const Array<scalar>* kc_ = nullptr;
    const Array<scalar>* epsc_ = nullptr;
    const Array<Vec3>* gradkc_ = nullptr;
    bool gradientDispersion_ = false;
    Array<CloudRandom> rndDevice_;
    // OpenFOAM 13: the cloud generator and its standard normal (dispersion).
    Array<Random13> rnd13Device_;
    // Spray breakup child parcels (ReitzKHRT): the records a move writes
    // (parent, state and properties at the breakup), and the children
    // created during injection moves (they join the cloud unmoved, before
    // their parent, as in OpenFOAM).
    double averageParcelMass_ = 0;
    // Atomization: the time at the end of the step, the ambient pressure and
    // the injectors' flow-rate tables on the device.
    double curTime_ = 0, pAmbient_ = 0;
    // patchPostProcessing cloud functions and the hits of the last move
    // (kPostHits slots per parcel, in hit order; postPatchSel_ per patch).
    int postSlots_ = 4;
    std::vector<PatchPostProcessingFn> postFns_;
    Array<PostHit> postHit_;
    Array<scalar> postHitY_;
    Array<label> postHitN_, postAny_;
    Array<char> postSel_;
    bool steadyWrite_ = false;
    // Steady clouds: the first evolve runs the constructed cloud functions;
    // every later one runs the copies restoreState left (no .dat file, time
    // origin 0, a fresh erosion field).
    bool steadyFirst_ = true;
    struct SteadyFnState {
        ParticleTracksFn tracks;
        std::vector<FacePostProcessingFn> faces;
        std::vector<ParticleCollectorFn> collectors;
        std::vector<double> cd, cd0;
        double cdTime0 = 0;
    };
    SteadyFnState storeSteadyFns() const;
    void restoreSteadyFns(const SteadyFnState& c);
    void writeFnsAtWrite(double time);
    // A cloud-function hit-slot overflow: thrown, or (deferOverflow_) noted
    // in overflowNeed_ and true returned (the caller skips the records).
    bool slotOverflow(const SlotOverflow& e);
    bool deferOverflow_ = false;
    std::array<long long, 4> overflowNeed_{};
    void collectPostHits(const ParcelArrays& P);
    std::string postRecord(const PatchPostProcessingFn& f, const PostHit& h, const scalar* Y, int nY, label origId,
                           label typeId, scalar mass0, label origProc = 0) const;
    void writePostFns(double time);
    std::string particleCountEntries() const;
    std::unique_ptr<ParticleTracksFn> tracksFn_;
    int trackSlots_ = 8;
    Array<label> trCount_, trN_;
    Array<PostHit> trRec_;
    Array<scalar> trY_;
    void writeTracks(double time);
    std::vector<FacePostProcessingFn> faceFns_;
    static constexpr int kFaceHits = 8;
    Array<char> faceSel_;  // per mesh face: in a facePostProcessing zone
    Array<label> fhN_, fhFace_;
    Array<scalar> fhMass_;
    void readFacePostProcessing(const std::string& name, const io::Dictionary& fd);
    void writeFaceFns(double time);
    // voidFraction: theta = sum over the sub-steps of dt*nParticle*volume
    // in each parcel's cell (postMove), per cell in parcel and sub-step
    // order, divided by deltaT*V after the evolve; written as <cloud>Theta.
    // v2412 ReynoldsNumber / WeberNumber / NusseltNumber / HeatTransferCoeff:
    // every parcel's number from the carrier values its evolve's
    // trackingData holds at the end, those of the last parcel moved
    // (setCellValues and cellValueSourceCorrection of its last sub-step),
    // and, for thermo clouds, the carrier viscosity and conductivity at the
    // parcel; reacting clouds' WeberNumber uses the carrier interpolated at
    // the parcel and the liquids' surface tension. Written at write times as
    // <time>/lagrangian/<cloud>/Re|We|Nu|htc.
    bool reOn_ = false, weOn_ = false, nuOn_ = false, htcOn_ = false;
    double weSigma_ = 0;
    static constexpr int kLastCarrier = 8;
    Array<scalar> lastCarrier_;  // per parcel: rhoc, Uc, muc, Tc, Cpc, set flag
    scalar tdRhoc_ = 0, tdMuc_ = 0, tdTc_ = 0, tdCpc_ = 0;
    Vec3 tdUc_{0, 0, 0};
    std::vector<scalar> reField_, weField_, nuField_, htcField_;
    bool numbersOn() const { return reOn_ || weOn_ || nuOn_ || htcOn_; }
    void captureLastCarrier(label n);
    void dimensionlessNumbers();
    void thermoNumbers();
    bool voidFraction_ = false, thetaValid_ = false;
    bool freezeParticles_ = false;  // v2412 FreezeParticles cloud function
    double evolveDeltaT_ = 1;
    Array<scalar> theta_;
    Array<label> vfN_, vfCell_, vfOff_, vfList_, vfFill_, vfTot_;
    Array<scalar> vfVal_;
    // particleErosion (Q, per boundary face, accumulated over the run) and
    // patchCollisionDensity (hits per area of every patch, and its rate
    // between writes): the last move's boundary hits (postPatch, before
    // the interaction), kWallHits slots per parcel.
    int wallSlots_ = 8;
    // v2412 patchInteractionFields: per boundary face the mass (nParticle
    // mass) and number of parcel hits of every patch (postPatch), written as
    // <cloud>:<name>:mass|count. resetMode is read, but v2412's reset zeroes
    // the internal field only, so the hits accumulate in every mode.
    struct PatchInteractionFieldsFn {
        std::string name;
        int resetMode = 0;  // 0 none, 1 timeStep, 2 writeTime
        std::vector<double> mass, count, massOut, countOut;
        bool ready = false;
    };
    std::vector<PatchInteractionFieldsFn> pifFns_;
    // v2412 particleHistogram (patches): the diameters and nParticle of the
    // first maxStoredParcels parcels hitting each patch between writes,
    // binned at writes (and accumulated).
    struct ParticleHistogramFn {
        std::string name;
        label nBins = 1;
        double maxStored = 0, lo = 0, hi = 0;
        std::vector<label> patches;
        std::vector<std::vector<double>> d, np, cumulative;
    };
    std::vector<ParticleHistogramFn> histFns_;
    // v2412 particleZoneInfo: every parcel that moved in a cellZone, per
    // (origProc, origId): its first time, diameter and mass there, its
    // latest position, diameter and mass, and the time it spent there.
    struct ParticleZoneInfoFn {
        struct Rec {
            label origId = -1, origProc = 0;
            Vec3 position{};
            double time0 = 0, age = 0, d0 = 0, d = 0, mass0 = 0, mass = 0;
        };
        std::string name, zone;
        std::vector<Rec> data;
        std::unordered_map<long long, std::size_t> index;
        std::vector<label> maxIDs;
        bool hasProps = false;
        // What the last write stored as the cloud properties (data, maxIDs):
        // decomposed, the master's combined list (others: empty lists).
        std::vector<Rec> propData;
        std::vector<label> propMaxIDs;
    };
    std::vector<ParticleZoneInfoFn> zoneFns_;
    Array<unsigned> zoneMask_;  // per cell: bit k for zoneFns_[k]'s zone
    Array<label> zN_;
    Array<ZoneHit> zHit_;
    double zoneTime_ = 0;  // OpenFOAM's time value during the move
    void collectZoneHits(label n);
    void writeZoneFns(double time);
    bool postHitsOn() const { return !postFns_.empty() || !pifFns_.empty() || !histFns_.empty(); }
    void writeHistograms(double time);
    bool erosionOn_ = false, collisionDensityOn_ = false, cdReady_ = false;
    std::vector<char> erosionPatch_;  // per patch
    double erosionP_ = 0, erosionPsi_ = 2, erosionK_ = 2, cdMinSpeed_ = -1, cdTime0_ = 0;
    std::vector<double> erosionQ_, cd_, cd0_, cdOut_, cdRate_;  // per boundary face
    Array<char> whSel_;
    Array<label> whN_, whFace_;
    Array<scalar> whQ_;
    Array<char> whC_;
    void collectWallHits(label n);
    std::vector<ParticleCollectorFn> collectors_;
    int collectSlots_ = 8;
    Array<Vec3> pcPlaneP_, pcPlaneN_;  // a point and the normal of each collector plane
    Array<label> pcN_;
    Array<CollectHit> pcHit_;
    void readParticleCollector(const std::string& name, const io::Dictionary& fd);
    void collectCollectorHits(label n);
    void writeCollectors(double time);
    void readWallHitFns(const std::string& name, const std::string& type, const io::Dictionary& fd);
    Array<double> injTabX_, injTabY_;
    Array<label> childCount_, childParent_;
    Array<TrackState> childState_;
    Array<Vec3> childU_;
    Array<scalar> childT_, childCp_, childRho_, childD_, childNp_, childMass0_, childY_, childSp_, childAge_;
    HostParcels pendingChildren_;
    // ThermoSurfaceFilm (see attachFilm).
    struct FilmSettings {
        int interaction = -1;  // -1 no model, 0 absorb, 1 bounce, 2 splashBai
        label patch = -1;      // polyMesh patch
        double deltaWet = 0, Adry = 0, Awet = 0, Cf = 0;
        int parcelsPerSplash = 2;
        label splashParcelType = -1, ejectedParcelType = -1;
        bool of13 = false;  // OpenFOAM 13 cloudFilmTransfer
        double dMinSplash = -1, dMaxSplash = -1;
        // v2412 KinematicSurfaceFilm on a finite-area film (velocityFilmShell):
        // ejected parcels at injectionOffset max(d, h), none below
        // minDiameter (-1: no limit); the absorbed mass is counted.
        bool areaFilm = false;
        double injectionOffset = 1.1, minDiameter = -1;
        std::string model = "thermoSurfaceFilm";
    } film_;
    std::vector<FilmEject> filmEject_;
    Array<scalar> filmDelta_;
    std::vector<std::string> doseG_;
    std::vector<std::vector<double>> doseFields_;
    std::vector<double> dose_;
    Array<Vec3> filmUw_, filmNf_, filmCf_;
    std::vector<label> filmFaces_;  // the film patches' faces (FvMesh numbering), in film face order
    Array<label> filmKOfB_;         // per boundary face: its film face index, -1 off the film
    // Per parcel of a move: the patch face of its film hit (-1 none) and
    // the sources it brings.
    Array<label> filmFace_;
    Array<scalar> filmMass_, filmPres_, filmEnergy_;
    Array<Vec3> filmMom_;
    std::vector<FilmHit> filmHits_;
    // SurfaceFilmModel / ThermoSurfaceFilm counters (since the last write,
    // and the totals at the last write or restart).
    mutable label filmTransferred_ = 0, filmSplashed_ = 0, filmInjected_ = 0;
    mutable label filmTransferred0_ = 0, filmInjected0_ = 0, filmSplashed0_ = 0;
    mutable double filmMassTransferred_ = 0, filmMassTransferred0_ = 0;
    // SurfaceFilmModel::info: the totals (restart value plus every
    // processor's count since the last write). Collective.
    struct FilmCounts {
        label transferred = 0, injected = 0, splashed = 0;
        double mass = 0;
    };
    FilmCounts filmCountsTotal() const;
    static constexpr int kMaxSplash = 8;
};

}  // namespace vela::lagrangian
