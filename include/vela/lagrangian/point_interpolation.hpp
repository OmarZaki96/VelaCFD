// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Cell-to-point interpolation of volume fields, with the weights of
// OpenFOAM's volPointInterpolation:
//   - points on no proper patch (only internal, empty or coupled faces):
//     inverse-distance weights of the cells around the point;
//   - points on a proper patch (not empty, not coupled): inverse-distance
//     weights of the boundary values of the proper-patch faces around the
//     point (face centre distance).
// Vector point values are then constrained as pointConstraints::constrain
// does: on symmetry and symmetryPlane patches (patch order) a point value v
// becomes (v + (I - 2 n n).v)/2 with the patch's point normal n, and the
// points on the edges of the patches get the transform of their combined
// constraints. Wedge constraints are not implemented: vector interpolation
// refuses wedge meshes (scalars are not transformed by constraints).

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/core/tensor.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {
struct MeshExtras;
}
namespace vela::parallel {
class SharedPoints;
}

namespace vela::lagrangian {

class PointInterpolation {
public:
    // extras: the case's boundary-file entries; in a decomposed run the
    // processor patches' points are shared with the neighbouring processors
    // (weights and values summed over all copies, as v1912's
    // syncPointList).
    PointInterpolation(const PolyMesh& mesh, const MeshGeometry& geometry, const io::MeshExtras* extras = nullptr);
    ~PointInterpolation();

    label nPoints() const { return nPoints_; }
    // True if vector point values need constraint transforms that are not
    // implemented (wedge patches).
    bool hasConstraintPatches() const { return constrained_; }
    // out[p] = sum of weights times the cell values (index < nCells) or the
    // boundary face values (index - nCells).
    void interpolate(const Array<scalar>& internal, const Array<scalar>& boundary, Array<scalar>& out) const;
    void interpolate(const Array<Vec3>& internal, const Array<Vec3>& boundary, Array<Vec3>& out) const;

    // Takes the patch-edge constraints of another interpolation of the same
    // mesh: v1912's pointConstraints (its patch-patch constraints) keep
    // those of their construction when the points move, while the symmetry
    // patch fields' point normals and the weights follow the mesh.
    void keepEdgeConstraintsOf(const PointInterpolation& o) {
        cornerPoints_ = o.cornerPoints_.clone();
        cornerT_ = o.cornerT_.clone();
    }

private:
    template <class T>
    void syncShared(Array<T>& out, bool largest = false) const;
    // Decomposed runs with separated coupled patches (translational cyclics
    // kept on a processor, processorCyclic patches): OpenFOAM's
    // syncUntransformedData, addSeparated, normalisation and
    // pushUntransformedData on the point values, at run time.
    template <class T>
    void syncSeparated(Array<T>& out) const;
    void addSeparated(std::vector<double>& v, int nComp) const;
    struct CyclicLink {
        int neighbour = 0, tag = 0;
        std::vector<label> sendPoints, receivePoints;  // reversed / natural patch point order
        bool rotated = false;
        Tensor forwardT{};  // turns received vectors into this side's frame
    };
    struct CyclicPairList {
        std::vector<std::pair<label, label>> pairs;
        bool rotated = false;
        Tensor forwardT{}, reverseT{};
    };
    bool separatedRuntime_ = false;
    std::vector<CyclicPairList> cyclicPairs_;  // per cyclic patch kept on this processor
    std::vector<CyclicLink> cyclicLinks_;                           // processorCyclic patches, patch order
    std::vector<label> normPoints_;                                 // boundary points and their normalisation
    std::vector<double> norm_;
    std::unique_ptr<parallel::SharedPoints> shared_;
    bool symmetryAnywhere_ = false;  // on any processor
    label nPoints_ = 0, nCells_ = 0;
    bool constrained_ = false;
    Array<label> offsets_, sources_;
    Array<scalar> weights_;
    // Rotational cyclic points: per point, the sources taken across with
    // their weights and rotation tensors (vector fields only).
    Array<label> rotPoints_, rotOffsets_, rotSources_, rotTransforms_;
    Array<scalar> rotWeights_;
    Array<Tensor> rotT_;
    // Symmetry patch points (one kernel per patch, in patch order) with the
    // point normals, then the patch-edge points with their constraint
    // tensors.
    std::vector<label> symStarts_;
    Array<label> symPoints_, cornerPoints_;
    Array<Vec3> symNormals_;
    Array<Tensor> cornerT_;
};

}  // namespace vela::lagrangian
