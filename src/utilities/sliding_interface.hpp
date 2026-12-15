// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's slidingInterface coupling (couple/decouple mode, as
// stitchMesh drives it): projection of the slave points onto the master
// zone, edge cuts, the enriched-patch cut faces and the polyTopoChange
// actions of coupleInterface, op for op.
#pragma once

#include <string>
#include <vector>

#include "primitive_patch.hpp"
#include "topo_change.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

struct SlidingTolerances {
    double pointMergeTol = 0.05;
    double edgeMergeTol = 0.01;
    label nFacesPerSlaveEdge = 5;
    label edgeFaceEscapeLimit = 10;
    double integralAdjTol = 0.05;
    double edgeMasterCatchFraction = 0.4;
    double edgeCoPlanarTol = 0.8;
    double edgeEndCutoffTol = 0.0001;
};

struct SlidingCouple {
    // Input: the mesh and its points, the master and slave zone faces (no
    // flips), their patches, zone indices and the face zone of every face.
    const PolyMesh* mesh = nullptr;
    const std::vector<PPoint>* points = nullptr;
    std::vector<label> masterFaces, slaveFaces;
    label masterPatch = -1, slavePatch = -1;
    label masterZone = -1, slaveZone = -1, cutFaceZone = -1;
    bool integral = true;
    bool binary = false;  // writeFormat of the modifier dictionary lists
    SlidingTolerances tol;
    std::string name, masterZoneName, slaveZoneName, cutPointZoneName, cutFaceZoneName, masterPatchName, slavePatchName;

    // In: per-face zone and flip of the mesh faces. Out: also of the added faces.
    std::vector<label> faceZone;
    std::vector<bool> faceZoneFlip;

    // Output: the faces as polyTopoChange holds them (mesh faces, then the
    // added ones), the added points (labels from the mesh point count on,
    // all in the cut point zone), the removed points and the
    // meshModifiers entry of the coupled interface.
    std::vector<TopoFace> faces;
    std::vector<PPoint> addedPoints;
    std::vector<label> addedMasterPoints;  // polyAddPoint master point (old label)
    std::vector<char> pointRemoved;
    std::string modifierDict;
};

// Throws io::refuse for configurations whose v1912 result is undefined
// (points that project onto no master face, cutting failures).
void coupleSlidingInterface(SlidingCouple& c, const char* tool);

}  // namespace vela::utilities
