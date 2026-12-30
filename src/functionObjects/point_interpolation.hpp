// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cell-to-point interpolation and the cellPoint interpolation scheme used by
// sampling (sets, probes, surfaces) and stream lines. The behaviour matches
// OpenFOAM v1912, found by black-box comparison of sampled values:
//  - a point value is the inverse-distance weighted average of the cell
//    values around the point (weights 1/|x_point - C_cell|), except on
//    points of non-coupled, non-empty patches, which take the
//    inverse-distance weighted average of the patch values of the boundary
//    faces around the point (weights 1/|x_point - Cf_face|);
//  - inside a cell, a value is interpolated linearly on tetrahedra made of
//    the cell centre and the triangles of a fan from each face's first
//    vertex: w0 * cell value + w1..w3 * point values.
// In decomposed runs the points on processor patches add the cells (or
// patch faces) of every processor sharing them, so point values are the
// serial ones; pointValues() is then collective (every processor calls it).
// Given the processor patches, the values are also added across
// processorCyclic patches of translational cyclics, in v1912's order
// (volPointInterpolation): collocated copies summed, then each cyclic and
// processorCyclic patch adds the other side's values (a point on two such
// patches adds both), then every copy takes the value of its copy on the
// lowest processor.
// The work is done on the host: sampling evaluates a few points per write.
#pragma once

#include <string>
#include <vector>

#include "vela/fv/vol_field.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::functionObjects {

class CellPointInterpolation {
public:
    explicit CellPointInterpolation(const PolyMesh& mesh);
    // Decomposed runs: also adds the values across processorCyclic patches
    // (see above). Collective.
    CellPointInterpolation(const PolyMesh& mesh, const std::vector<parallel::ProcessorPatch>& processorPatches);

    // Point values (one per mesh point) of a field.
    template <class T>
    std::vector<T> pointValues(const fv::VolField<T>& f) const;
    template <class T>
    std::vector<T> pointValues(const std::vector<T>& cellValues, const std::vector<T>& boundaryValues) const;

    // Linear interpolation weights of x in cell `cell`: w[0] on the cell
    // value, w[1..3] on the values of points p[0..2].
    struct Weights {
        label cell = -1;
        label p[3] = {0, 0, 0};
        scalar w[4] = {0, 0, 0, 0};
    };
    Weights weights(const Vec3& x, label cell) const;
    // v2412 cellPointWeight::findTetrahedron: the cell's tets (its faces in
    // OpenFOAM's cells() order, owned faces first, each fanned from its
    // tet base point `base[face]`) in turn; the first holding x within
    // small, else the nearest (tetrahedron::nearestPoint), weights extended
    // outside it.
    Weights weightsV2412(const Vec3& x, label cell, const std::vector<label>& base) const;

    template <class T>
    static T interpolate(const Weights& w, const std::vector<T>& cellValues, const std::vector<T>& pointValues) {
        const std::size_t c = static_cast<std::size_t>(w.cell);
        return w.w[0] * cellValues[c] + w.w[1] * pointValues[static_cast<std::size_t>(w.p[0])] +
               w.w[2] * pointValues[static_cast<std::size_t>(w.p[1])] +
               w.w[3] * pointValues[static_cast<std::size_t>(w.p[2])];
    }

    // True when some point values miss contributions from across a coupled
    // patch other than processor and translational cyclic patches, which
    // this implementation does not add.
    bool coupledPoints() const { return coupledPoints_; }

    // OpenFOAM 13/14 volPointInterpolation at the points of the original
    // faces of nonConformalCyclic couples (serial runs): a point's boundary
    // factor f is the largest uncoupled fraction of its boundary faces; the
    // cells around it weigh (1 - f)/d (none when f is 1), each stitched part
    // of a face the neighbour cell at (1 - f) a/d from its centre seen
    // across, each uncoupled part its boundary value at f a/d from the
    // part's centre (a: the part's share of the poly face's area).
    // False when the mesh has such couples but the weights were left as
    // they are (decomposed runs, rotational couples).
    bool foundationNonConformal(const FvMesh& fvMesh);

    const MeshGeometry& geometry() const { return geo_; }
    // The points moved (same topology; g = computeGeometry(mesh) of the
    // moved points): the geometry, weights and constraints renewed from the
    // kept sources, as a new interpolation would make them. Not with AMI
    // sides (amiPoints(): their weights follow the geometry). Collective.
    void meshMoved(const MeshGeometry& g);
    // The interpolation weights: per point, sources (cell >= 0, or
    // -(boundary face)-1) and weights; pointValues() without the coupled
    // sums and constraints.
    const std::vector<label>& pointOffsets() const { return pointOffsets_; }
    const std::vector<label>& pointSources() const { return pointSources_; }
    const std::vector<scalar>& pointWeights() const { return pointWeights_; }
    // pointValues()' symmetry/wedge constraints on the listed points only:
    // each point's transforms in the same order.
    void constrainPoints(std::vector<Vec3>& v, const std::vector<label>& points) const;
    // pointValues()' coupled sums (processor copies, cyclic and
    // processorCyclic sides; collective) on a full-size vector, and the
    // points they read or write. AMI sides are not listed (amiPoints()).
    template <class T>
    void synchronise(std::vector<T>& v) const;
    std::vector<label> synchronisedPoints() const;
    bool amiPoints() const { return !amiPairs_.empty(); }
    const std::vector<label>& cellFaceOffsets() const { return cellFaceOffsets_; }
    const std::vector<label>& cellFaces() const { return cellFaces_; }

private:
    void build(const std::vector<parallel::ProcessorPatch>* processorPatches);
    // Adds the coupled contributions to point data (v1912 order, above).
    template <class T>
    // maxCopy: the copies end with the largest of them (OpenFOAM's
    // constrain, syncUntransformedData with maxMagSqrEqOp: interpolateOne
    // pushes no master value), else with their master's.
    void syncPoints(std::vector<T>& v, bool maxCopy = false) const;
    template <class T>
    void sumShared(std::vector<T>& v, bool masterOnly) const;

    const PolyMesh& mesh_;
    MeshGeometry geo_;  // in PolyMesh numbering
    // Per point: sources (cell index >= 0, or -(boundary face index)-1) and
    // normalised weights.
    std::vector<label> pointOffsets_, pointSources_;
    std::vector<scalar> pointWeights_;
    // OpenFOAM v2412 volPointInterpolation with separated coupled patches:
    // per point, 1 / (interpolated one) on boundary points (empty otherwise).
    std::vector<scalar> separatedNorm_;
    std::vector<label> cellFaceOffsets_, cellFaces_;
    bool coupledPoints_ = false;
    label nShared_ = 0;               // points shared with other processors
    bool foundationRules_ = false;    // OpenFOAM 13 point synchronisation across cyclics
    std::vector<label> sharedEntry_;  // per point: entry among them, or -1
    std::vector<char> sharedMaster_;  // per point: this processor holds the master copy
    // processorCyclic patches of translational cyclics: per face vertex (in
    // face order) the point, and the patch points (first occurrence) with
    // the face-vertex slot the neighbour's value arrives in.
    struct ProcCyclic {
        int neighbProcNo = -1;
        int tag = 0;
        std::vector<label> slotPoints;             // own point of every face-vertex slot
        std::vector<std::pair<label, label>> add;  // (point, slot of the neighbour's value)
    };
    std::vector<ProcCyclic> procCyclic_;
    // Translational cyclic patches (owner sides, in patch order): matched
    // point pairs. OpenFOAM's cyclicPointPatchField::swapAddSeparated adds
    // each side's value to the other, patch by patch.
    std::vector<std::vector<std::pair<label, label>>> cyclicPairs_;
    template <class T>
    void addCyclic(std::vector<T>& v) const;
    // OpenFOAM v2412 cyclicAMIPointPatchField::swapAddSeparated (no
    // transform), per owner-side cyclicAMI patch: each side's point
    // values go to its faces (mean of the face's points), through the AMI
    // weights to the other side's faces (a face under lowWeightCorrection
    // keeps its own value) and back to that side's points (inverse distance
    // from the point to the face centres), and are added there.
    struct AmiSide {
        std::vector<label> points;                        // patch points (first appearance)
        std::vector<std::vector<label>> facePoints;       // per patch face: local points
        std::vector<label> pointFaceOffsets, pointFaces;  // CSR per local point
        std::vector<scalar> pointFaceWeights;
        std::vector<label> donorOffsets{0}, donorFaces;  // per face: other side's local faces (-1: own)
        std::vector<scalar> donorWeights;
        bool gathered = false;  // decomposed: donor faces among every process's faces of the other side
    };
    std::vector<std::pair<AmiSide, AmiSide>> amiPairs_;
    void buildAmi();
    template <class T>
    void addAmi(std::vector<T>& v) const;
    // Point constraints of symmetry, symmetryPlane and wedge patches.
    struct PointOp {
        bool project = false;  // wedge: projection; symmetry: mean with the reflection
        std::vector<label> points;
        std::vector<Vec3> normals;
    };
    std::vector<PointOp> patchOps_;
    // Per point: its (patch op, index) entries in constrain()'s order,
    // built on first use by constrainPoints.
    mutable std::vector<label> pointOpOffsets_;
    mutable std::vector<std::pair<label, label>> pointOps_;
    mutable std::vector<label> pointCorner_;  // per point: corner entry or -1
    std::vector<label> cornerPoints_;
    std::vector<int> cornerRank_;
    std::vector<Vec3> cornerDir_;
    void makeConstraints();
    void constrain(std::vector<Vec3>& v) const;
    void constrain(std::vector<SymmTensor>& v) const;
};

// Whether a patch type couples its faces to other cells (no patch values
// of its own for point interpolation).
bool isCoupledPatchType(const std::string& type);

}  // namespace vela::functionObjects
