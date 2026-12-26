// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Direct simulation Monte Carlo cloud of OpenFOAM v1912 (dsmcFoam and
// dsmcInitialise), written from its documented algorithm:
//   - inflow (FreeStream: Bird eqn 4.22 fluxes, eqn 12.5 normal velocities),
//   - ballistic move of every parcel with barycentric tracking (wall
//     interaction models on walls, reflection on symmetry planes, removal on
//     other patches),
//   - stochastic binary collisions in each cell (Bird's no-time-counter
//     scheme with 8 sub-cells; variable hard sphere, optionally with
//     Larsen-Borgnakke internal energy exchange),
//   - the cell fields rhoN, rhoM, dsmcRhoN, linearKE, internalE, iDof,
//     momentum and the wall fields q and fD.
// Every random number comes from one OpenFOAM Random stream (seed 0) in
// OpenFOAM's order, so the cloud runs on the host, one parcel at a time.

#include <limits>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::lagrangian {

struct DsmcConstProps {
    std::string name;
    double mass = 0, d = 0, omega = 0;
    int iDof = 0;
};

struct DsmcParcel {
    TrackState s;
    Vec3 U;
    scalar Ei = 0;
    label typeId = -1;
    label origProc = 0, origId = 0;
};

// A volume field on the host: cell values and per-patch values (nc
// components each), with the patch types of the field file.
struct DsmcField {
    io::FieldData data;
    int nc = 1;
    std::vector<double> cells;
    std::vector<std::vector<double>> patches;
};

class DsmcCloud {
public:
    // Reads constant/<name>Properties. initialise: the dsmcInitialise
    // constructor (no models, no fields read); otherwise dsmcFoam's (the
    // fields and the parcels of startTime are read).
    DsmcCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const std::string& startTime,
              std::ostream& log, bool initialise);

    // dsmcInitialise: fills the cells from system/dsmcInitialiseDict.
    void initialise(const io::Dictionary& dict);
    // One time step (DSMCCloud::evolve) and the summary (DSMCCloud::info).
    void evolve(double deltaT);
    void info();

    // lagrangian/<name> and uniform/lagrangian/<name> of a time directory.
    void write(const std::string& timeDir, int precision) const;
    // The fields written at write times (dsmcFoam), or only
    // <name>SigmaTcRMax (dsmcInitialise).
    std::vector<io::FieldData> fieldData() const;

    const std::string& name() const { return name_; }
    std::size_t size() const { return parcels_.size(); }

private:
    struct Inflow {
        std::vector<label> patches;
        std::vector<label> typeIds;
        std::vector<double> numberDensities;
        // [patch][molecule][face]
        std::vector<std::vector<std::vector<double>>> accumulators;
    };

    DsmcField readField(const std::string& field, int nc) const;
    DsmcField makeField(const std::string& field, int nc, const io::DimensionSet& dims, double value,
                        const std::string& patchType) const;
    io::FieldData toFieldData(const DsmcField& f) const;
    void evaluateBoundaries(DsmcField& f) const;
    void readParcels(const std::string& timeDir);

    double gaussNormal();
    label randomIndex(label start, label end);
    Vec3 equipartitionLinearVelocity(double T, double mass);
    double equipartitionInternalEnergy(double T, int iDof);
    // particle(mesh, position, celli): locate by tracking from the cell
    // centre.
    TrackState locate(const Vec3& position, label cell) const;
    void addNewParcel(const Vec3& position, label cell, const Vec3& U, double Ei, label typeId);
    Vec3 position(const TrackState& s) const;

    void inflow(double deltaT);
    void move(double deltaT);
    // The rest of a parcel's step; transfer: it stopped on a processor face.
    void track(DsmcParcel& p, double deltaT, bool& keep, bool& transfer);
    void transferParcels(std::vector<DsmcParcel>& onProcessorFaces, double deltaT);
    // Processor patch values: the neighbouring processor's cell values.
    void swapProcessorValues(DsmcField& f) const;
    void hitWallPatch(DsmcParcel& p, double deltaT);
    void wallInteraction(DsmcParcel& p, label patch, label patchFace);
    void collisions(double deltaT);
    double sigmaTcR(const DsmcParcel& P, const DsmcParcel& Q) const;
    void collide(DsmcParcel& P, DsmcParcel& Q);
    double energyRatio(double ChiA, double ChiB);
    void resetFields();
    void calculateFields();

    std::string name_;
    const io::Case& case_;
    const TrackMesh& mesh_;
    TrackMeshView view_;
    bool v2412_ = false;  // OpenFOAM v2412 random draw order
    std::ostream& log_;
    std::string propsFile_, startTime_;
    std::vector<std::string> typeIdList_;
    std::vector<DsmcConstProps> constProps_;
    double nParticle_ = 0;
    CloudRandom rnd_;
    // OpenFOAM 13 (Foundation) runs: its generator (seeded 149382906, or
    // 971501 for dsmcInitialise) and the standard normal distribution's own
    // generator, the first draw of the cloud's.
    bool of13_ = false;
    Random13 rnd13_, normal13_;
    double u01() { return of13_ ? rnd13_.scalar01() : rnd_.sample01(); }
    // VSMALL: v1912 1e-300, OpenFOAM 13 vSmall the smallest normal double.
    double vSmall() const { return of13_ ? std::numeric_limits<double>::min() : 1e-300; }
    bool hasGauss_ = false;
    double gauss_ = 0;
    std::vector<DsmcParcel> parcels_;
    label nextOrigId_ = 0;
    bool initialiseOnly_ = false;
    int precision_ = 6;

    // Models: 0 none, 1 VariableHardSphere, 2 LarsenBorgnakkeVariableHardSphere.
    int collisionModel_ = 0;
    double Tref_ = 0, relaxationCollisionNumber_ = 0;
    // 0 SpecularReflection, 1 MaxwellianThermal, 2 MixedDiffuseSpecular.
    int wallModel_ = 0;
    double diffuseFraction_ = 0;
    bool freeStream_ = false;
    Inflow inflow_;

    std::vector<double> remainder_;
    DsmcField sigmaTcRMax_, q_, fD_, rhoN_, rhoM_, dsmcRhoN_, linearKE_, internalE_, iDof_, momentum_, boundaryT_,
        boundaryU_;
    std::vector<double> V_;
    std::vector<Vec3> faceAreas_;
    // OpenFOAM solutionD / geometricD: -1 for an empty (or wedge) direction.
    int solutionD_[3] = {1, 1, 1};
    // cyclic patches: the neighbour patch of each patch (-1: not cyclic)
    std::vector<label> cyclicNbr_;
    // and its forwardT (rotational cyclics: the velocity of a parcel that
    // arrives on the patch is rotated by it)
    std::vector<Tensor> cyclicForwardT_;
    std::vector<char> cyclicRotational_;
    // Decomposed runs: the processor patches.
    std::vector<parallel::ProcessorPatch> procPatches_;
};

}  // namespace vela::lagrangian
