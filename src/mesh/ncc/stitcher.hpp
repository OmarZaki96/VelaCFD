// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The face geometry of a mesh with OpenFOAM 13 non-conformal cyclic couples
// once stitched (OpenFOAM 13's fvMeshStitcher on a static, serial mesh):
// each owner-side original patch is intersected with its neighbour's (the
// patch intersection), every overlapping face pair becomes a face of both
// nonConformalCyclic patches (with the target-side overlap as its area and
// centre), the original faces keep what is left of their area (plus the
// error parts that close the projected volumes), and the edge parts move
// the faces around the original patches' edges so that every cell stays
// closed.
#pragma once

#include <string>
#include <vector>

#include "ncc_vec.hpp"

namespace vela::ncc {

// OpenFOAM's transformer as cyclicTransform builds it for a couple: a
// rotation T (rows), a translation t, or both (positions go to T p + t).
// The transform of a patch takes its neighbour's positions to this side.
struct NccTransform {
    bool rotates = false, translates = false;
    T3 T{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    D3 t{};

    bool identity() const { return !rotates && !translates; }
    D3 transform(const D3& v) const { return rotates ? dot(T, v) : v; }
    D3 invTransform(const D3& v) const {
        if (!rotates) return v;
        return {T.x.x * v.x + T.y.x * v.y + T.z.x * v.z, T.x.y * v.x + T.y.y * v.y + T.z.y * v.z,
                T.x.z * v.x + T.y.z * v.y + T.z.z * v.z};
    }
    D3 transformPosition(const D3& p) const {
        if (translates && !rotates) return p + t;
        if (!translates && rotates) return dot(T, p);
        if (translates && rotates) return dot(T, p) + t;
        return p;
    }
    D3 invTransformPosition(const D3& p) const {
        if (translates && !rotates) return p - t;
        if (!translates && rotates) return invTransform(p);
        if (translates && rotates) return invTransform(p - t);
        return p;
    }

    // cyclicTransform: rotationAngle in degrees about the (normalised)
    // axis through centre, or a separation.
    static NccTransform rotational(const D3& axis, const D3& centre, double angleDegrees);
    static NccTransform translational(const D3& separation);
};

// The mesh the stitcher works on: OpenFOAM polyMesh layout, double points.
struct StitchMesh {
    std::vector<D3> points;
    std::vector<int> faceOffsets, faceVertices;  // CSR faces
    std::vector<int> owner;                      // per face
    int nInternalFaces = 0;
    struct PatchRange {
        int start = 0, size = 0;
    };
    std::vector<PatchRange> patches;
    // The cyclic patch pairs (patch < nbrPatch), face i of one coupled with
    // face i of the other, and the transform of patch (nbrPatch -> patch;
    // valid false if it could not be made): OpenFOAM syncs the edge parts
    // of the original patches across them.
    struct Cyclic {
        int patch = -1, nbrPatch = -1;
        NccTransform transform;
        bool valid = true;
    };
    std::vector<Cyclic> cyclics;
    int nFaces() const { return static_cast<int>(owner.size()); }
};

// A nonConformalCyclic patch: its original patch and its neighbour
// nonConformalCyclic patch (mesh patch indices), and its transform. The
// side with the lower patch index owns the couple.
struct NccCoupleSpec {
    int patch = -1, origPatch = -1, nbrPatch = -1;
    NccTransform transform;
    // 1/0: this side owns the couple or not (a couple between regions says
    // so); -1: the lower patch index owns it.
    int owner = -1;
};

struct StitchResult {
    // Per mesh patch (empty but for the nonConformalCyclic patches): the
    // stitched faces, as their original (poly) faces and their geometry.
    // Face k of a patch couples with face k of its neighbour patch.
    std::vector<std::vector<int>> polyFaces;
    std::vector<std::vector<D3>> Sf, Cf;
    // nonConformalMappedWall patches (set by the caller): the faces of its
    // original patch plus those of the neighbour region's (-1 elsewhere),
    // which size the faces kept on a moving mesh, the same on both sides.
    std::vector<int> pairOrigSize;
    // And the neighbour region's original (poly) face of each stitched face,
    // in that region's numbering.
    std::vector<std::vector<int>> nbrPolyFaces;
    // A processor's nonConformalMappedWall patches (decomposed stitch): its
    // faces are in blocks by the processor of the neighbour face's cell, and
    // this is where each processor's block starts (OpenFOAM 13's
    // procOffsets); empty elsewhere.
    std::vector<std::vector<int>> procOffsets;
    // The mesh faces whose area or centre the stitch changes (original
    // patch faces and faces at their edges), with the new geometry.
    std::vector<int> changedFaces;
    std::vector<D3> changedSf, changedCf;
    // Their areas (and magnitudes) and centres before the stitch (set by
    // the caller).
    std::vector<double> changedPolyMagArea;
    std::vector<D3> changedPolySf, changedPolyCf;
};

// OpenFOAM's face::areaAndCentre of mesh face f.
void meshFaceAreaAndCentre(const StitchMesh& mesh, int f, D3& area, D3& centre);

StitchResult stitch(const StitchMesh& mesh, const std::vector<NccCoupleSpec>& couples);

// OpenFOAM 13's nonConformalCyclicPolyPatch rays (the particle crossing,
// patchToPatches::rays on the current points): per nonConformalCyclic patch
// and face of its original patch, the faces of the neighbour's original
// patch (local indices) whose boxes overlap it, in OpenFOAM's order.
std::vector<std::vector<std::vector<int>>> rayCandidates(const StitchMesh& mesh,
                                                         const std::vector<NccCoupleSpec>& couples);

}  // namespace vela::ncc

namespace vela {
struct Patch;
// The transform of a nonConformalCyclic patch (its transformType entries).
ncc::NccTransform nonConformalTransform(const Patch& p);
}  // namespace vela
