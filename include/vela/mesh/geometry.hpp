// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela {

namespace ncc {
struct StitchResult;
}

// Primitive geometric quantities of a polyhedral mesh.
struct MeshGeometry {
    std::vector<Vec3> faceCentres;    // Cf
    std::vector<Vec3> faceAreas;      // Sf (area-weighted normal)
    std::vector<Vec3> cellCentres;    // C
    std::vector<scalar> cellVolumes;  // V
    // OpenFOAM 13 non-conformal couples (nonConformalCyclic patches): the
    // stitched faces of the couples; the face geometry above is already
    // the stitched one. Null without such patches.
    std::shared_ptr<const ncc::StitchResult> stitch;
    // Optional backend copies of cellCentres and faceCentres (equal bit for
    // bit, e.g. DeviceGeometry::toHost's source), so a device consumer need
    // not upload them again. Null when absent; set only by the code that
    // owns both copies, for the lifetime of that geometry.
    const Vec3* deviceCellCentres = nullptr;
    const Vec3* deviceFaceCentres = nullptr;
};

// Computes face and cell geometry with the same decomposition OpenFOAM uses
// (face triangles around the vertex average; cell pyramids around the face
// centre average), so results match OpenFOAM to round-off on the same mesh.
// Runs once at start-up on the host; the result is then uploaded.
// cyclicACMI patches: their faces share the area with the faces of their
// nonOverlapPatch (same geometry) by the overlap fraction (mask) of each
// face, as in OpenFOAM's cyclicACMIPolyPatch.
// Meshes with OpenFOAM 13 nonConformalCyclic patches are stitched as
// OpenFOAM 13 does (vela/mesh/ncc) once the cells are built: the original
// patches' faces and the faces at their edges get the stitched geometry,
// the cells keep theirs.
MeshGeometry computeGeometry(const PolyMesh& mesh);
// The geometry of the poly faces and cells before the stitch (the same as
// computeGeometry without non-conformal couples).
MeshGeometry computePolyGeometry(const PolyMesh& mesh);
// The stitch of computeGeometry (no-op without nonConformalCyclic or
// nonConformalMappedWall patches).
void stitchNonConformalCouples(const PolyMesh& mesh, MeshGeometry& g);

// The particle crossing of a mesh's nonConformalCyclic couples (OpenFOAM
// 13's nonConformalCyclicPolyPatch::ray candidates, on the mesh's current
// points): per boundary face (index face - nInternalFaces), the neighbour
// original-patch faces (poly faces) a particle leaving through it may
// enter, for each of the couples of its original patch in patch order.
// offsets has nBoundaryFaces + 1 entries; both empty without couples.
void nonConformalRayFaces(const PolyMesh& mesh, std::vector<label>& offsets, std::vector<label>& faces);
// OpenFOAM 13 couples between regions (nonConformalMappedWall) are
// stitched with the meshes of the regions they reach: multi-region solvers
// give the reader of a region's polyMesh (as stored in the case) before
// they build the regions' meshes.
using RegionMeshReader = std::function<std::shared_ptr<const PolyMesh>(const std::string& region)>;
void setNonConformalRegionMeshReader(RegionMeshReader reader);
// computePolyGeometry with the mesh's points replaced by `points` (one
// per mesh point), then the stitch of computeGeometry.
MeshGeometry computePolyGeometry(const PolyMesh& mesh, const Vec3* points);
// The same with the mesh's points replaced by `points` (one per mesh point).
MeshGeometry computeGeometry(const PolyMesh& mesh, const Vec3* points);

// Centre and area vector of one face (computeGeometry's face part).
void faceCentreAndArea(const PolyMesh& mesh, label face, Vec3& centre, Vec3& area);
// OpenFOAM 13 face centres (face::areaAndCentre) for Foundation cases; set
// with the case dialect (io::setFoundationDialect).
void setFoundationGeometry(bool on);
bool foundationGeometry();

// Volume swept by each face of `mesh` when its points move linearly from
// oldPoints to newPoints (the mesh's own points are not used). Positive
// when the face moves along its normal. Each face is fanned into triangles
// around its vertex average, and each triangle's swept volume is exact for
// linear vertex motion, so a rigid motion gives every closed cell a total
// of zero to round-off.
std::vector<scalar> faceSweptVolumes(const PolyMesh& mesh, const std::vector<Vec3>& oldPoints,
                                     const std::vector<Vec3>& newPoints);

// The face-area factors of the cyclicACMI patches (mask, from the overlap
// with the neighbour patch) and of their nonOverlapPatch faces (1 - mask),
// from the unscaled face geometry; empty without cyclicACMI patches.
// Implemented with the AMI weights (coupling.cpp).
std::vector<std::pair<label, scalar>> acmiFaceScales(const PolyMesh& mesh, const MeshGeometry& faceGeometry);
// A cyclicACMI `scale` (OpenFOAM v2412: the overlap scaled in time) is
// refused unless the solver rescales the faces at every time step
// (fv::AcmiScaling); set before the mesh is built.
void allowAcmiScale(bool on);
bool acmiScaleAllowed();
// The overlap mask of each face of cyclicACMI patch `patchIndex` (the AMI
// coverage clamped to [tolerance, 1 - tolerance]), from the unscaled face
// geometry `faceGeometry`; and the tolerance.
std::vector<scalar> acmiOverlapMask(const PolyMesh& mesh, const MeshGeometry& faceGeometry, label patchIndex);
scalar acmiMaskTolerance();

// Basic quality metrics, a subset of OpenFOAM's checkMesh.
struct MeshQuality {
    scalar minVolume{0};
    scalar maxVolume{0};
    scalar totalVolume{0};
    scalar maxNonOrthogonality{0};  // degrees, over internal faces
    scalar avgNonOrthogonality{0};  // degrees, over internal faces
    scalar maxSkewness{0};          // OpenFOAM definition, all faces
    scalar maxCellOpenness{0};      // |sum(Sf)| / sum(|Sf|) per cell; ~0 for closed cells
};

MeshQuality checkMesh(const PolyMesh& mesh, const MeshGeometry& geo);

}  // namespace vela
