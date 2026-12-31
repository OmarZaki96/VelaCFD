// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The clouds of OpenFOAM 13's Lagrangian library (libLagrangianCloud: the
// "kinematicParticleCloud" function object and its cloud function objects),
// reproduced so that a case gives the same particles:
//  - the cloud lives in constant/Lagrangian/<cloud> (LagrangianModels,
//    physicalProperties), system/Lagrangian/<cloud> (LagrangianSchemes,
//    LagrangianSolution) and <time>/Lagrangian/<cloud> (one file per field,
//    the injected values in each field's `sources`);
//  - a time step tracks every particle in sub-steps (at most
//    maxTimeStepFraction of the step, and maxCellLengthScaleFraction of the
//    cell's cbrt(V) per sub-step), with linear displacements, and solves
//    the particle equations over each sub-step's time (Euler ddt, implicit
//    drag), then crosses the faces hit (patch velocity conditions);
//  - particles are kept in OpenFOAM's order: the injected ones appended,
//    then sorted by group (complete first) with a stable bin partition.
// Supported: one-way (function object) kinematicParticle clouds and
// two-way (fvModel) parcel clouds in a compressible carrier, the
// patchInjection model with a size distribution or a uniform size and the
// carrier velocity, SchillerNaumannDrag, gravity and turbulentDispersion,
// escapeVelocity, reboundVelocity and stickVelocity patches, the
// flowRateNumber parcel number, and the cloudAge function. A parcel cloud
// accumulates its momentum source of the carrier (cellPoint) over the
// step. Everything else is refused by name. Host code; serial runs only.

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/fv/function1.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"

namespace vela {
struct PolyMesh;
struct MeshGeometry;
}  // namespace vela

namespace vela::io {
class Case;
}

namespace vela::lagrangian {

class TrackMesh;
class PointInterpolation;

// OpenFOAM's string hash (Bob Jenkins' lookup3 hashlittle, seed 0): the seed
// of a generator named by a word (randomGenerator::seed(word)).
std::uint32_t openfoamStringHash(const std::string& s, std::uint32_t seed = 0);

// The text of an OpenFOAM file after its FoamFile header, without comments.
std::string fileBody13(const std::string& text);
// A value as OpenFOAM writes it: a number, or a list "( a b )", "N( a b )"
// or "N{ a }" of values (nested), parsed from `pos`.
struct Value13 {
    double x = 0;
    bool list = false;
    std::vector<Value13> items;
};
Value13 parseValue13(const std::string& text, std::size_t& pos, const std::string& where);

class Cloud13 {
public:
    // cloudName: the function object's cloud (its name); nu: the carrier's
    // kinematic viscosity (uniform); startTime: the time directory to read.
    Cloud13(const std::string& cloudName, const io::Case& c, const PolyMesh& mesh, const MeshGeometry& geometry,
            const TrackMesh& trackMesh, scalar nu, const std::string& startTime);
    // A parcel cloud (the parcelCloud fvModel) in a compressible carrier
    // with gravity g.
    Cloud13(const std::string& cloudName, const io::Case& c, const PolyMesh& mesh, const MeshGeometry& geometry,
            const TrackMesh& trackMesh, const std::string& startTime, const Vec3& g);
    ~Cloud13();
    bool parcel() const { return parcel_; }
    bool turbulentDispersion() const { return turbDisp_; }
    // The carrier of a parcel cloud at the start of the time step (the
    // fvModel's correct, before the first PIMPLE iteration: the old-time
    // values are the same): cell and boundary velocities, and cell density,
    // viscosity, k and epsilon (k and epsilon only with dispersion).
    void solveCoupled(double t, double dt, long long timeIndex, const Array<Vec3>& U, const Array<Vec3>& UB,
                      const Array<scalar>& rho, const Array<scalar>& mu, const Array<scalar>* k,
                      const Array<scalar>* epsilon);
    // The carrier momentum source of the last solve (CarrierEqn<vector>::Su:
    // the accumulated allDiagonalSu of the particles' Uc equations); the
    // momentum equation's source gets Su/deltaT subtracted.
    const std::vector<Vec3>& carrierSu() const { return carrierSu_; }

    // The cloudAge function object adds the age field.
    void addAge() { age_ = true; }

    // One time step at time t (the end of the step) of length dt; U and U0
    // are the carrier's cell and boundary velocities at the end and the
    // start of the step.
    void solve(double t, double dt, long long timeIndex, const Array<Vec3>& U, const Array<Vec3>& UB,
               const Array<Vec3>& U0, const Array<Vec3>& U0B);

    // Writes <timeDir>/Lagrangian/<cloud>.
    void write(const std::string& timeDir, const std::string& timeName, double timeValue, int precision) const;

    std::size_t size() const { return p_.size(); }
    bool hasAge() const { return age_; }

    // A particle's field values, for the distribution function objects.
    struct Values {
        Vec3 U{};
        scalar d = 0, age = 0;
    };
    // The particles' values, in file order.
    std::vector<Values> values() const;
    // Called with the particles that reached a patch, in OpenFOAM 13's
    // postCrossFaces order: the injected particles of an injection (on its
    // patch, with their injected values), and after each face crossing the
    // particles of each patch group, patch by patch (values after the
    // patch's velocity condition).
    using PatchObserver = std::function<void(label patch, const std::vector<Values>& particles)>;
    void addPatchObserver(PatchObserver f) { observers_.push_back(std::move(f)); }
    const std::string& name() const { return name_; }

private:
    struct Particle {
        Bary y;
        label cell = -1, face = -1, faceTri = -1;
        scalar fraction = 0, fraction0 = 0;
        Vec3 U{};
        scalar d = 0, age = 0;
        // Parcel clouds: the parcel's number of particles and density; the
        // turbulent dispersion state (fractionTurb, tTurb, Uturb).
        scalar number = 1, rho = 0;
        scalar fractionTurb = 0, tTurb = 0;
        Vec3 Uturb{};
        // The state kept to the next step (a stuck particle's patch state),
        // -2 for none.
        int stored = -2;
        int state = 0;  // 0 complete, 1 inInternalMesh (in a cell), 2 on an internal face,
                        // 3 + patch: on a boundary face, -1 to be removed
    };
    struct PatchVelocity {
        int type = 0;  // 0 escape, 1 rebound, 2 stick, 3 processor
        scalar e = 1, mu = 0;
    };
    struct Injection {
        std::string name, patch;
        label patchIndex = -1, start = 0;
        std::shared_ptr<fv::Function1<scalar>> numberRate;
        scalar numberDeferred = 0;
        Random13 global, local, globalStart, localStart;
        long long timeIndex = -1;
        std::vector<scalar> faceSumArea;
        std::vector<scalar> procSumArea;  // cumulative patch area over the processors
        std::vector<std::vector<scalar>> faceTriSumArea;
        bool carrierU = true;
        Vec3 U{};
        bool dDistribution = false;
        scalar d = 0;
        Distribution13 dist, distStart;
        long long distTimeIndex = -1;
        // Parcel clouds: the number source (flowRateNumber: the mass or the
        // volume flow rate, uniformSize number 0, surfaceArea 2, volume 3,
        // mass 4) and the injected density.
        std::shared_ptr<fv::Function1<scalar>> flowRate;
        bool massFlowRate = true;
        int uniformSize = 0;
        scalar rho = 0;
        // The sources as OpenFOAM 13 writes them (the entries of the
        // source's dictionary at the given precision), by field.
        std::map<std::string, std::function<std::string(int)>> sources;
    };

    void readModels(const io::Case& c);
    void readFields(const io::Case& c, const std::string& startTime);
    void readModelStates(const io::Case& c, const std::string& dir);
    void readParticles(const std::string& dir);
    void inject(double t, double dt, long long timeIndex);
    Vec3 interpolateUc(const Particle& p) const;
    scalar trackToFace(Particle& p, const Vec3& displacement, scalar fraction) const;
    void calculate(std::vector<label>& sub, double dt);
    void calculateParcels(std::vector<label>& sub, double dt);
    void trackSub(std::vector<label>& sub, double dt);
    void accumulate(const std::vector<label>& sub, const std::vector<Vec3>& values);
    void solveSteps(double t, double dt, long long timeIndex);
    scalar cellValue(const std::vector<scalar>& v, const Particle& p) const;
    void partition();

    std::string name_;
    const PolyMesh& mesh_;
    const MeshGeometry& geometry_;
    const TrackMesh& trackMesh_;
    TrackMeshView view_;
    std::unique_ptr<PointInterpolation> pointInterp_;
    scalar nu_ = 0, rhoByRhoc_ = 0;
    bool parcel_ = false;
    Vec3 g_{};
    bool gravity_ = false, turbDisp_ = false;
    std::vector<int> modelOrder_;  // the momentum sources in model order: 0 gravity, 1 drag, 2 dispersion
    std::string turbDispName_;
    scalar Cmu75_ = 0;
    int maxDiscreteEddies_ = 32;
    Random13 turbRnd_, turbRndStart_;
    std::vector<bool> patchIsWall_;
    // The LagrangianModels in order, for their uniform/<name>State files:
    // kind 0 no state, 1 a patchInjection (index), 2 turbulentDispersion.
    struct ModelState {
        std::string name;
        int kind = 0;
        std::size_t injection = 0;
    };
    std::vector<ModelState> modelStates_;
    // The boundaryField entries of the fields as OpenFOAM 13 writes them,
    // by field and patch (calculated where not given).
    std::map<std::string, std::vector<std::function<std::string(int)>>> patchEntries_;
    // The carrier of a coupled solve (host copies) and the source.
    std::vector<scalar> rhoc_, muc_, kc_, epsc_;
    std::vector<Vec3> carrierSu_;
    // cellPointLagrangianAccumulator: each point's cells (ascending) and
    // their weights (inverse distance, normalised).
    std::vector<std::vector<label>> pointCells_;
    std::vector<std::vector<scalar>> pointCellWeights_;
    std::vector<label> pointAccumulating_;
    // Decomposed runs: the processor patches (LagrangianMesh processor
    // patches move the particles to the neighbour) and the points shared
    // with other processors (the accumulation's syncPointList).
    std::vector<parallel::ProcessorPatch> procPatches_;
    std::vector<int> procPatchOf_;  // per mesh patch: index in procPatches_, -1
    std::unique_ptr<parallel::SharedPoints> shared_;
    std::vector<char> pointShared_;
    void crossProcessors();
    void setupParallel(const io::Case& c);
    scalar maxTimeStepFraction_ = 1, maxCellLengthScaleFraction_ = 1;
    int nCorrectors_ = 0;
    bool UcCellPoint_ = true;
    bool drag_ = false;
    bool age_ = false;
    std::vector<scalar> cellLengthScale_;
    std::vector<PatchVelocity> patchU_;
    std::vector<Injection> injections_;
    std::vector<Particle> p_;
    std::vector<PatchObserver> observers_;
    void notify(label patch, std::size_t begin, std::size_t end, const std::vector<int>* group = nullptr) const;
    // The carrier during a solve: cell values and point values, at the end
    // and the start of the step.
    const Array<Vec3>* U_ = nullptr;
    const Array<Vec3>* U0_ = nullptr;
    std::vector<Vec3> Uh_, U0h_;
    std::vector<Vec3> UP_, U0P_;
};

}  // namespace vela::lagrangian
