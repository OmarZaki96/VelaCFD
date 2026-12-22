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
    int nFaces() const { return static_cast<int>(owner.size()); }
};

// A nonConformalCyclic patch: its original patch and its neighbour
// nonConformalCyclic patch (mesh patch indices). The side with the lower
// patch index owns the couple.
struct NccCoupleSpec {
    int patch = -1, origPatch = -1, nbrPatch = -1;
};

struct StitchResult {
    // Per mesh patch (empty but for the nonConformalCyclic patches): the
    // stitched faces, as their original (poly) faces and their geometry.
    // Face k of a patch couples with face k of its neighbour patch.
    std::vector<std::vector<int>> polyFaces;
    std::vector<std::vector<D3>> Sf, Cf;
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

}  // namespace vela::ncc
