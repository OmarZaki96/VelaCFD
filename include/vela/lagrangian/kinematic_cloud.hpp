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
//   - injection: manualInjection (positions file, fixed sizes);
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
#include "vela/lagrangian/pair_collision.hpp"
#include "vela/lagrangian/track_mesh.hpp"

namespace vela::lagrangian {

// Per-patch behaviour when a parcel hits a boundary face.
struct PatchRule {
    int kind = 0;  // 0: escape (deleted), 1: stick, 2: rebound, 3: none (stays on the face)
    scalar e = 1, mu = 0;
    int wall = 0;  // wallPolyPatch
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

// Parcel data on the host (for injection, compaction, I/O).
struct HostParcels {
    std::vector<TrackState> state;
    std::vector<Vec3> U, f, angularMomentum, torque;
    std::vector<scalar> d, rho, nParticle, age;
    std::vector<label> origId, typeId, active;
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
    Array<label> origId, typeId, active, keep;
    // Patch interaction of the last move: 0 none, else 1 + 3*patch + k with
    // k = 0 escape through a non-wall patch, 1 wall escape, 2 stick.
    Array<label> fate;
    // CollidingParcel: collision force, angular momentum and torque, and the
    // collision records (pair: other origId and tangential overlap; wall:
    // relative position and tangential overlap).
    Array<Vec3> f, angularMomentum, torque;
    Array<label> nPair, pairId, nWall;
    Array<Vec3> pairData, wallPRel, wallData;
    label size() const { return state.size(); }
    HostParcels download() const;
    void upload(const HostParcels& h);  // keep = 1
};

class KinematicCloud {
public:
    KinematicCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const Vec3& g, std::ostream& log);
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
    void setPointValues(const Array<scalar>* rhoP, const Array<Vec3>* UP, const Array<scalar>* muP) {
        rhoP_ = rhoP;
        UP_ = UP;
        muP_ = muP;
    }
    // KinematicCloud::evolve for the time step ending at `time`.
    void evolve(double time, double deltaT);
    // Reads the cloud of time directory `timeDir` (lagrangian/<name>/ and
    // uniform/lagrangian/<name>/), if it has one.
    void readRestart(const std::string& timeDir);
    // Writes lagrangian/<name>/ in time directory `dir`.
    void write(const std::string& dir, int precision) const;
    label size() const { return parcels_.size(); }

    // Moves every parcel (KinematicParcel::move); public for nvcc lambdas.
    void move(ParcelArrays& p, scalar trackTime, bool injection);

private:
    void readProperties();
    void inject(double time, double deltaT);
    void halfStep(scalar dt);
    void linearTrack(scalar dt);
    void info() const;

    std::string name_;
    const io::Case& case_;
    const TrackMesh& mesh_;
    Vec3 g_;
    std::ostream& log_;

    // solution
    bool active_ = true, transient_ = true;
    bool colliding_ = true;  // a CollidingCloud (basicKinematicCollidingCloud)
    std::unique_ptr<PairCollision> collision_;
    const Array<Vec3>* Ub_ = nullptr;
    scalar maxCo_ = 1;
    int interpRho_ = 0, interpU_ = 0, interpMu_ = 0;  // 0 cell, 1 cellPoint
    int integration_ = 0;                             // 0 Euler, 1 analytical
    // constantProperties
    scalar rho0_ = 0, rhoMin_ = scalar(1e-15);
    label parcelTypeId_ = -1;
    scalar minParticlesPerParcel_ = 1;
    label injectorId_ = -1;
    // forces
    bool drag_ = false, gravity_ = false;
    // patches
    bool wallInteraction_ = false;  // standardWallInteraction (per-patch statistics)
    std::vector<PatchRule> rulesHost_;
    Array<PatchRule> rules_;
    std::vector<std::string> patchNames_;
    mutable std::vector<WriteSum> stickMass_, escapeMass_;
    std::vector<label> stickN_, escapeN_;

    // manualInjection
    std::string injectorName_;
    std::vector<Vec3> injPositions_;
    std::vector<label> injCells_;
    std::vector<scalar> injDiameters_;
    Vec3 injU0_;
    double SOI_ = 0, time0_ = 0, timeStep0_ = 0, massTotal_ = 0, volumeTotal_ = 0;
    scalar nParticleFixed_ = 1;
    int parcelBasis_ = 2;  // 0 mass, 1 number, 2 fixed
    label parcelsAddedTotal_ = 0, nInjections_ = 0;
    double massInjected_ = 0;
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
