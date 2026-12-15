// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Soft-sphere (DEM) collisions of a kinematic cloud: OpenFOAM v1912's
// pairCollision model with the pairSpringSliderDashpot pair model and the
// wallLocalSpringSliderDashpot or wallSpringSliderDashpot wall model.
//
// Every parcel is one device thread. A thread sums the forces of all its
// contacts itself, in the order OpenFOAM's PairCollision visits them (the
// pairs of earlier cells, then those of its own cell, then its own
// interaction list), so each pair is evaluated twice, once per side; the
// two evaluations give exactly opposite forces. Tangential overlaps are kept
// per parcel in collision records (a fixed number of slots per parcel).
//
// The direct interaction lists (cells within maxInteractionDistance of each
// cell, by bounding box, and the wall faces near each cell) are built once
// on the host. Their order differs from OpenFOAM's octree order, so a
// parcel with contacts in several neighbour cells sums them in another
// order (round-off).

#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/lagrangian/track_mesh.hpp"

namespace vela::lagrangian {

// Collision record slots per parcel.
constexpr int kPairRecords = 24;
constexpr int kWallRecords = 12;

struct ParcelArrays;

class PairCollision {
public:
    // `coeffs`: pairCollisionCoeffs; E, nu: the parcels' youngsModulus and
    // poissonsRatio; `file`: for messages.
    PairCollision(const io::Dictionary& coeffs, const TrackMesh& mesh, scalar youngsModulus, scalar poissonsRatio,
                  const std::string& file);

    // Number of move-collide sub-cycles for a step of deltaT
    // (PairCollision::nSubCycles: the larger of the pair and wall models').
    label nSubCycles(const ParcelArrays& p, double deltaT) const;
    // f and torque of every parcel from its contacts (PairCollision::collide)
    // over a (sub-)step of deltaT; `wallU`: the carrier velocity on the
    // boundary faces (index face - nInternalFaces).
    // Failures are flagged on the device; checkStatus() reports them.
    void collide(ParcelArrays& p, scalar deltaT, const Array<Vec3>& wallU);
    // Before a step's move-collide sub-cycles: clears the failure flag.
    void resetStatus();
    // After them: one host copy of the flag, throws as OpenFOAM fails.
    void checkStatus();
    // The mesh moved: the wall faces' centres and normals follow the points
    // (the interaction lists stay those of the mesh at construction, as
    // OpenFOAM's InteractionLists).
    void meshMoved();
    // The carrier velocity field whose wall values move the walls
    // (pairCollisionCoeffs U).
    const std::string& UName() const { return UName_; }

    // Per-wall-patch contact properties (public: captured by device lambdas).
    struct WallProps {
        scalar Estar, Gstar, alpha, b, mu, cohesionEnergyDensity;
        int cohesion;
    };

private:
    void buildInteractionLists();
    void cellOccupancy(const ParcelArrays& p);

    const TrackMesh& mesh_;
    std::string file_;
    std::string UName_ = "U";
    // pairSpringSliderDashpot
    scalar Estar_ = 0, Gstar_ = 0, alpha_ = 0, b_ = 0, mu_ = 0, cohesionEnergyDensity_ = 0;
    scalar collisionResolutionSteps_ = 1, volumeFactor_ = 1, forceRampTime_ = -1;
    bool useEquivalentSize_ = false, cohesion_ = false;
    // wall model, per patch (index into the arrays below, -1: not a wall)
    bool wallLocal_ = true;
    scalar wallCollisionResolutionSteps_ = 1, wallVolumeFactor_ = 1;
    bool wallUseEquivalentSize_ = false;
    std::vector<label> patchMap_;
    std::vector<WallProps> wallPropsHost_;
    Array<WallProps> wallProps_;
    Array<label> patchMapDev_;
    label maxEstarIndex_ = -1;
    scalar maxInteractionDistance_ = 0;

    // Interaction lists (CSR over cells): dil (cells c' > c), its inverse
    // (cells c' < c that list c), and the wall faces near each cell.
    Array<label> dilOffsets_, dil_, rdilOffsets_, rdil_, wfOffsets_, wf_;
    // Wall face geometry: centre (face::centre) and unit normal.
    Array<Vec3> faceCentre_, faceNormal_;
    // Cell occupancy (parcel indices by cell, in parcel order).
    Array<label> occOffsets_, occ_, occFill_, occTot_;
    Array<label> failed_;
    // Per-parcel values the pair loop reads for every neighbour: position,
    // equivalent diameter, mass, angular velocity.
    Array<Vec3> pos_, omega_;
    Array<scalar> dEff_, mass_;
};

}  // namespace vela::lagrangian
