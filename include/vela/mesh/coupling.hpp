// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// Coupled patches (cyclic, cyclicAMI and, with multi-GPU runs, processor)
// as ghost cells.
//
// Every face of a coupled patch gets one ghost cell, numbered after the
// owned cells (cell index nCells + g) in patch order, patch face order. The
// FvMesh turns each such face into an extra internal face whose neighbour is
// its ghost, so every fv operator treats coupled faces exactly like internal
// faces. A ghost holds the neighbour side's value as seen from this side
// (OpenFOAM's patchNeighbourField):
//
//     ghost = R_g ( sum_k w_k value[donor_k] )
//
// with R_g the patch's rotation (identity unless rotational) and the donors
// the cells across the coupling: one donor with weight 1 for cyclic, the
// AMI-interpolated cells for cyclicAMI, none for processor patches (their
// ghosts are filled by a halo exchange instead).
struct Couplings {
    label nGhosts = 0;

    // Per mesh patch: first ghost of the patch, or -1 if it is not coupled.
    std::vector<label> patchGhostStart;

    // Per ghost (all of size nGhosts):
    std::vector<label> ghostFace;  // the polyMesh boundary face it belongs to
    // OpenFOAM coupled-patch delta (fvPatch::delta(): from the owner cell
    // centre to the neighbour cell centre as seen from this side); the ghost
    // cell centre is C[owner] + delta.
    std::vector<Vec3> delta;
    std::vector<scalar> weight;         // owner interpolation weight (fvPatch::weights())
    std::vector<label> ghostTransform;  // index into transforms, -1 for none
    // Donor cells, CSR over ghosts (donorOffsets has nGhosts+1 entries).
    std::vector<label> donorOffsets;
    std::vector<label> donorCells;
    std::vector<scalar> donorWeights;
    // The neighbour patch face of each donor (polyMesh face index), -1 for
    // an AMI face below lowWeightCorrection (its own cell).
    std::vector<label> donorFaces;

    std::vector<Tensor> transforms;  // rotation tensors (neighbour -> this side)
    // OpenFOAM 13 nonConformalCyclic ghosts: their face is a stitched part
    // of their poly face (ghostFace), with its own area and centre. Empty
    // without such patches, else one entry per ghost (ghostOwnGeometry 0
    // for the other ghosts).
    std::vector<char> ghostOwnGeometry;
    // Per patch: the number of stitched faces of a nonConformalCyclic
    // patch (which has no poly faces), else -1. Empty without such patches.
    std::vector<label> stitchedPatchSize;
    std::vector<Vec3> ghostSf, ghostCf;
    // Per ghost (empty when there are none): 1 for the placeholders after
    // the stitched faces of a moving nonConformalCyclic patch (left out of
    // the cells' face lists and the matrices).
    std::vector<char> ghostPlaceholder;
    // Per donor, index into transforms (-1 for none), applied to the
    // donor's value before the weighting; empty when no donor has one
    // (OpenFOAM v2412 cyclicPeriodicAMI with a rotational periodic patch:
    // values of rank > 0 interpolated in cylindrical coordinates).
    std::vector<label> donorTransform;

    // cyclicACMI faces without overlap: their ghost is zero (one donor,
    // weight 0) but the matrix coefficient still goes on the owner's
    // diagonal (OpenFOAM's coupled internalCoeffs).
    std::vector<label> uncoveredGhosts;
    // Ghosts whose donor weights are not normalised (OpenFOAM v2412
    // cyclicPeriodicAMI: overlap area over face area): the face's whole
    // coefficient still goes to the diagonal, shared by w / sum(w).
    std::vector<label> rawWeightGhosts;

    // Per mesh patch, cyclicAMI only: the translation t of the point map
    // x -> R x + t taking the neighbour side's points onto this side (R the
    // patch's transform, identity if none); empty when there is no AMI.
    std::vector<Vec3> patchPointShift;
    // Per donor, cyclicPeriodicAMI only: the period multiple added to the
    // donor's points (its periodic image); empty without such patches.
    std::vector<Vec3> donorPointShift;

    // Per mesh patch: the neighbouring process of a processor patch, -1
    // otherwise (empty when there are no processor patches).
    std::vector<int> patchNeighbProc;
    // Per mesh patch: the message tag offset of a processor patch
    // (parallel::ProcessorPatch::tag), 0 otherwise or empty.
    std::vector<int> patchProcTag;

    // cyclicAMI pairs split between processes (decomposed runs): their
    // ghosts are halo ghosts (no donors here; parallel::AmiHalo fills
    // them). For the wall-distance wave, the faces of both halves are
    // numbered across all processes: all of patchA's faces in process order,
    // then all of patchB's; donorFaces lists, per local face (patchA's,
    // then patchB's), the global faces it overlaps (CSR in donorOffsets).
    struct SplitAmi {
        label patchA = -1, patchB = -1;
        std::vector<label> facesA, facesB;  // faces per process
        std::vector<label> donorOffsets{0};
        std::vector<label> donorFaces;
        std::vector<char> ownCell;  // per local face: below lowWeightCorrection
        // cyclicPeriodicAMI: per donor, the shift of the periodic image the
        // overlap was found with (empty otherwise; see donorPointShift).
        std::vector<Vec3> donorPointShift;
    };
    std::vector<SplitAmi> splitAmi;

    bool empty() const { return nGhosts == 0; }
    // True if any ghost has more than one donor or a weight other than 1.
    bool weighted() const;
};

// Builds the ghost cells of the cyclic and cyclicAMI patches of a mesh
// (geometry from computeGeometry). Throws for inconsistent patch pairs
// (missing neighbourPatch, different face counts for cyclic, ...).
// Coupled patch types VelaCFD cannot handle are refused (io::refuse) by the
// solvers before this is reached.
Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& geometry);
// The same, leaving out the patches with skip[patch] set (patchGhostStart
// -1; split cyclicAMI pairs are added by parallel::addSplitAmiCouplings).
Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& geometry, const std::vector<char>& skip);

// Per boundary face: 1 - mask on the faces of the nonOverlapPatch of a
// cyclicACMI (the fraction of the face not overlapped), 1 elsewhere; empty
// without cyclicACMI patches.
std::vector<scalar> acmiNonOverlapWeights(const PolyMesh& mesh);
// Per boundary face: the area fraction OpenFOAM v2412 keeps on the faces
// of a cyclicACMI patch (its mask) and of its nonOverlapPatch (1 - mask),
// -1 on other faces; empty without cyclicACMI patches.
std::vector<scalar> acmiAreaFractions(const PolyMesh& mesh);

// True for patch types that buildCouplings turns into ghost cells.
bool isCoupledPatchType(const std::string& patchType);

// Per face of the cyclicAMI patch `patchIndex`: the sum of its AMI weights
// before normalisation (overlap area over face area) and the number of
// neighbour faces it overlaps (OpenFOAM's AMIWeights statistics).
struct AmiFaceStats {
    std::vector<double> weightSum;
    std::vector<label> nNeighbours;
};
AmiFaceStats amiFaceStats(const PolyMesh& mesh, const MeshGeometry& geometry, label patchIndex);

// Faces kept for a non-conformal patch on a moving mesh (stitched again at
// every move): the stitched ones, then placeholders.
label nonConformalGhostCapacity(label nOrig, label nNbrOrig);
// Per face of the untransformed cyclicAMI patch `patchIndex`: the faces of
// its neighbour patch it overlaps (local indices, CSR in offsets) and the
// normalised weights that interpolate the neighbour's face values onto it
// (OpenFOAM's AMI interpolateToSource/ToTarget).
struct AmiPatchWeights {
    std::vector<label> offsets{0}, faces;
    std::vector<double> weights;
};
AmiPatchWeights amiPatchWeights(const PolyMesh& mesh, const MeshGeometry& geometry, label patchIndex);

// The AMI of the cyclicAMI patch `patchIndex` over its neighbour: per face
// (CSR offsets), the neighbour faces it overlaps in OpenFOAM's walk order
// (the source's srcAddress, the target's tgtAddress) and the normalised
// weights, and the covered fraction of each face.
struct AmiAddressing {
    std::vector<label> offsets, faces;
    std::vector<scalar> weights, coverage;
};
AmiAddressing amiAddressing(const PolyMesh& mesh, const MeshGeometry& geometry, label patchIndex);
// Area of the overlap of two planar polygons projected onto the plane with
// unit normal n through o (the AMI face overlap; non-convex faces allowed).
double polygonOverlapArea(const std::vector<Vec3>& a, const std::vector<Vec3>& b, const Vec3& o, const Vec3& n);

// Face-area-weighted AMI weights of the target faces onto each source face
// (OpenFOAM faceAreaWeightAMI with requireMatch: the overlap areas, each
// face's normalised by their sum), found by brute force over bounding boxes.
// CSR: offsets (src.size() + 1 entries), faces (target indices), weights.
// A source face that overlaps no target face has no entries.
struct FaceAreaWeights {
    std::vector<label> offsets, faces;
    std::vector<double> weights;
};
// requireMatch false: the overlaps over the source face's own area instead
// (uncovered parts then lower the weights). maxDistance2 > 0 skips target
// faces whose centre lies that far (squared, along the source normal) from
// the source face's plane; minCosAngle > -1 those whose normal, reversed,
// makes a smaller cosine with the source normal (OpenFOAM advancingFrontAMI).
struct FaceAreaWeightControls {
    bool requireMatch = true;
    double maxDistance2 = -1;
    double minCosAngle = -1;
};
FaceAreaWeights faceAreaWeights(const std::vector<std::vector<Vec3>>& src, const std::vector<std::vector<Vec3>>& tgt,
                                const FaceAreaWeightControls& controls = {});

// Rotation by `angle` radians about the unit axis `axis` (Rodrigues).
Tensor rotationAbout(const Vec3& axis, scalar angle);
// Smallest rotation turning unit vector a onto unit vector b (OpenFOAM
// rotationTensor(a, b)).
Tensor rotationOnto(const Vec3& a, const Vec3& b);

// The rotation taking the neighbour patch's side onto patch p's side
// (OpenFOAM's coupledPolyPatch forwardT of p), identity for translational
// and collocated couplings (isIdentity tells which).
Tensor cyclicForwardTransform(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nbr,
                              bool& isIdentity);

// Overset patches are refused by buildCouplings unless the overset solvers
// allow them (before they build their mesh).
void allowOversetPatches(bool allow);

// OpenFOAM 13 nonConformalCyclic couples on moving meshes are stitched
// again at every move only for the solvers that map their face fields
// across the new stitch (before they read their mesh); elsewhere they run
// as cyclicAMI pairs.
void allowMovingNonConformalStitch(bool allow);
bool movingNonConformalStitchAllowed();
// OpenFOAM 13 non-conformal couples between regions (nonConformalMappedWall)
// stitched again at every move: set by the multi-region solver for a case
// with a moving region.
void allowMovingRegionCouples(bool allow);
bool movingRegionCouplesAllowedNow();
// Decomposed runs whose solver stitches non-conformal couples across
// processors (parallel/split_ncc): the nonConformalProcessorCyclic patches
// are read as such instead of turning the couples into cyclicAMI pairs.
// The number of ghosts kept for a moving nonConformalCyclic (or
// nonConformalProcessorCyclic) patch whose original patches have nOrig and
// nNbrOrig faces: the stitched faces, then placeholders.
label nonConformalGhostCapacity(label nOrig, label nNbrOrig);

void allowDecomposedNonConformalStitch(bool allow);
bool decomposedNonConformalStitchAllowed();

}  // namespace vela
