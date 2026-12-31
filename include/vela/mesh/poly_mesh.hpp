// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela {
namespace io {
class Dictionary;
}

// Coupling settings of a cyclic or cyclicAMI patch (boundary-file entries
// neighbourPatch, transform, separationVector, rotationAxis, ...).
struct PatchCoupling {
    std::string neighbourPatch;
    // OpenFOAM transform type: "" / "unknown" / "coincidentFullMatch" /
    // "noOrdering" (derived from the geometry), "translational",
    // "rotational".
    std::string transform;
    Vec3 separation{};        // translational: separationVector
    Vec3 rotationAxis{};      // rotational
    Vec3 rotationCentre{};    // rotational
    scalar rotationAngle{0};  // rotational, degrees (if hasRotationAngle)
    bool hasSeparation{false};
    bool hasRotationAngle{false};
    // cyclicAMI options
    scalar lowWeightCorrection{-1};  // < 0: off (OpenFOAM default)
    // v2412 cyclicAMI `fraction`: the part of the displacement a particle
    // crossing the couple is advanced (untracked) on the receiving side.
    scalar fraction{0};
    std::string nonOverlapPatch;     // cyclicACMI: the blockage patch
    // cyclicACMI (OpenFOAM v2412): the boundary-file entry of a `scale`
    // PatchFunction1 of time (the patch dictionary), which multiplies the
    // overlap mask; the owner's scales both halves. acmiScaleValue is its
    // value at the current time, set by the solver (fv::AcmiScales); < 0
    // while unset (the geometry refuses then).
    std::shared_ptr<const io::Dictionary> acmiScale;
    mutable scalar acmiScaleValue{-1};
    bool hasScale{false};  // cyclicACMI (v2412): a `scale` PatchFunction1
    // The boundary-file entry holding `scale` (its PatchFunction1 is built
    // by the solvers that rescale the overlap in time, fv/acmi_scaling).
    std::shared_ptr<const io::Dictionary> scaleOwner;
    std::string periodicPatch;       // cyclicPeriodicAMI: the cyclic that repeats the geometry
    std::string originalPatch;       // nonConformalCyclic: the patch it is stitched from
    // OpenFOAM 13 nonConformalMappedWall: the region of the neighbour patch
    // and whether this side owns the couple (its original patch is the
    // source of the intersection).
    std::string neighbourRegion;
    bool nonConformalOwner{false};
    // nonConformalProcessorCyclic (a decomposed run): the nonConformalCyclic
    // patch it carries the cross-processor part of, and the processor on the
    // other side.
    std::string referPatch;
    int neighbProcNo{-1};
    // nonConformalCyclic on a moving mesh: stitched again at every move,
    // with room for more stitched faces than the first stitch makes.
    bool stitchMoving{false};
    bool AMIRequireMatch{true};
    scalar matchTolerance{scalar(1e-4)};  // coupledPolyPatch default
    // cyclicPeriodicAMI: the stored number of periodic transforms (updated
    // each time the AMI is rebuilt, as OpenFOAM's nTransforms_), the
    // number of sectors and the iteration limit of the replication.
    mutable int nTransforms{0};
    mutable int nTransformsIn{0};
    mutable std::size_t geometryHash{0};
    mutable bool hasGeometryHash{false};
    int nSectors{0};
    int maxIter{36};
    // OpenFOAM v2412 createAMIFaces (dynamicMotionSolverFvMeshAMI): the
    // faces of a cyclicAMI pair are split so that each face meets one face
    // of the neighbour (a copy of a face per extra overlap, after the
    // original faces). amiPartner gives, per face, the neighbour patch face
    // it meets; amiFaceAreas the face's area vector, which replaces the
    // one from its points once the cells are built (the cells keep the
    // copies' raw geometry, as v2412's). Empty: not split.
    std::vector<label> amiPartner;
    std::vector<Vec3> amiFaceAreas;
    // Decomposed runs: amiPartner indexes the neighbour patch gathered over
    // all processes (process order, each process's faces in its order), and
    // the patch is split on every process (also where it has no faces).
    bool amiPartnerGlobal{false};
    // Read from a mesh written with createAMIFaces (reconstructPar only).
    bool amiSplitRead{false};
    // A cyclicAMI half gathered from a decomposed run: the number of faces
    // of each process (process order). v2412 builds such an AMI as its
    // distributed form (each process's source faces walked against the
    // target faces near them). Empty: not gathered.
    std::vector<label> gatheredProcFaces;
    std::string amiMethod;  // the AMIMethod entry, empty without one
    // The number of original faces, and srcSize/tgtSize as v2412 writes
    // them (the owner side's source and target sizes, 0 on the neighbour).
    label amiOriginalSize{0};
    label amiSrcSize{0}, amiTgtSize{0};
};

// Sampling settings of a mappedPatch / mappedWall patch (boundary-file
// entries sampleMode, sampleRegion, samplePatch, offsetMode, offset,
// offsets, distance), and the sampled cell of each face once resolved
// (resolveMappedPatches, nearestCell mode).
// sampleCells entry of a nearestFace sample on an internal or empty-patch
// face: the sampled value is zero (OpenFOAM fills only patch values).
constexpr label kZeroSample = -2;

struct PatchMapping {
    std::string sampleMode;
    // OpenFOAM v2412 multi-world runs: the world sampled (empty: this one)
    // and whether its values come through the syncObjects database.
    std::string sampleWorld;
    bool sampleDatabase{false};
    std::string sampleRegion;
    std::string samplePatch;
    std::string offsetMode;  // uniform / nonuniform / normal
    // OpenFOAM 13 mappedInternal (meshSearch::findCell, indexedOctree
    // findInside): a point on a face shared by two cells samples the
    // lower-numbered one, not the one with the nearer centre.
    bool lowestCell{false};
    Vec3 offset{};
    std::vector<Vec3> offsets;
    scalar distance{0};
    // sampleMode nearestPatchFaceAMI: the AMI controls (AMIMethod,
    // requireMatch, lowWeightCorrection, reverseTarget or flipNormals).
    std::string amiMethod{"faceAreaWeightAMI"};
    bool amiRequireMatch{true};
    scalar amiLowWeightCorrection{-1};
    bool amiReverse{false};
    scalar amiMaxDistance2{-1};
    scalar amiMinCosAngle{-1};
    // OpenFOAM Foundation mapped patch without a transformType: the
    // translation OpenFOAM computes from the two patches' area-weighted
    // centroids (none when they coincide) becomes the uniform offset.
    bool autoTransform{false};
    // One per face; -1 if sampled on another rank. A cell index for
    // nearestCell; a boundary-face index (polyMesh face - nInternalFaces)
    // for nearestPatchFace, which samples the boundary value of that face.
    std::vector<label> sampleCells;
    // nearestPatchFace/nearestFace: sampleCells/sendCells are boundary
    // faces; kZeroSample (nearestFace on an internal or empty face) samples zero.
    bool samplesFaces{false};
    // Decomposed runs: the cells this rank samples for other ranks and the
    // faces whose value comes from another rank, CSR by rank (the send and
    // receive lists of a rank pair are in the same order).
    std::vector<int> sendProcs;
    std::vector<label> sendOffsets;  // sendProcs.size()+1 entries (or empty)
    std::vector<label> sendCells;
    std::vector<int> recvProcs;
    std::vector<label> recvOffsets;  // recvProcs.size()+1 entries (or empty)
    std::vector<label> recvFaces;    // patch-local face indices
};

// A boundary patch: a contiguous range of boundary faces, exactly as in
// OpenFOAM's constant/polyMesh/boundary file.
struct Patch {
    std::string name;
    std::string type;        // "patch", "wall", "symmetryPlane", "empty", "cyclic", ...
    label start{0};          // first face index (global face numbering)
    label size{0};           // number of faces
    PatchCoupling coupling;  // cyclic / cyclicAMI only
    PatchMapping mapping;    // mappedPatch / mappedWall only
};

// Host-side mesh topology in OpenFOAM polyMesh layout:
//  - faces are polygons (vertex lists, stored CSR-style),
//  - every face has an owner cell; internal faces also have a neighbour,
//  - internal faces come first, ordered upper-triangular (by owner, then
//    neighbour), with owner < neighbour and the face normal pointing from
//    owner to neighbour,
//  - boundary faces follow, grouped by patch, normals pointing outwards.
// This is the format read from and written to OpenFOAM cases; the GPU solver
// works on the derived FvMesh.
// Wall patch types (OpenFOAM's wallPolyPatch and the mapped wall derived
// from it): wall functions and wall distance apply to both.
// OpenFOAM 13's mappedExtrudedWall (the fluid side of an extruded film or
// solid region) is a wallPolyPatch too.
// OpenFOAM 13's nonConformalMappedWall (a couple of two regions' walls) too.
inline bool isWallPatchType(const std::string& type) {
    return type == "wall" || type == "mappedWall" || type == "mappedExtrudedWall" || type == "nonConformalMappedWall";
}

struct PolyMesh {
    std::vector<Vec3> points;
    std::vector<label> faceOffsets;   // size nFaces()+1
    std::vector<label> faceVertices;  // point indices, faceOffsets-delimited
    std::vector<label> owner;         // size nFaces()
    std::vector<label> neighbour;     // size nInternalFaces()
    std::vector<Patch> patches;
    label nCells{0};

    label nPoints() const { return static_cast<label>(points.size()); }
    label nFaces() const { return static_cast<label>(owner.size()); }
    label nInternalFaces() const { return static_cast<label>(neighbour.size()); }
    label nBoundaryFaces() const { return nFaces() - nInternalFaces(); }

    // Number of vertices of face f and pointer to them.
    label faceSize(label f) const { return faceOffsets[f + 1] - faceOffsets[f]; }
    const label* face(label f) const { return faceVertices.data() + faceOffsets[f]; }

    // Validate structural invariants (sizes, index ranges, upper-triangular
    // ordering, patch coverage). Throws std::runtime_error with a description
    // of the first problem found.
    void validate() const;

    // OpenFOAM's symmetryPlane rule: every face normal of a symmetryPlane
    // patch must equal the patch's mean normal (to |difference|^2 <= 1e-15),
    // else OpenFOAM stops when it builds the mesh. The mean is the average
    // of the unit face normals, or with areaWeighted (v2412 and later) the
    // normalised sum of the face area vectors, zero-area faces skipped.
    // Throws std::runtime_error naming the patch and the first bad face.
    void checkSymmetryPlanes(bool areaWeighted) const;

    // Index of the patch containing boundary face f, or -1 for internal faces.
    label whichPatch(label f) const;
};

}  // namespace vela
