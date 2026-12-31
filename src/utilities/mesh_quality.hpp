// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Mesh-quality checks of OpenFOAM v1912's snappyHexMesh (motionSmoother::
// checkMesh with polyMeshGeometry's face checks), the face decomposition
// base points (polyMeshTetDecomposition) and findCell (FACE_DIAG_TRIS).
// Each check repeats OpenFOAM's arithmetic so faces on a threshold are
// counted the same way.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities::quality {

// meshQualityControls entries (looked up recursively, as OpenFOAM does).
// OpenFOAM 13 (`of13`) has no minArea or minTriangleTwist checks.
struct Controls {
    double maxNonOrtho = 0, minVol = 0, minTetQuality = 0, maxConcave = 0, minArea = 0;
    double maxIntSkew = 0, maxBounSkew = 0, minWeight = 0, minVolRatio = 0, minTwist = 0;
    double minTriangleTwist = 0, minFaceFlatness = -1, minDet = 0;
    // A decomposed run's sum over the processors of the counts printed
    // (none: this processor's).
    long long (*sum)(long long) = nullptr;
    // OpenFOAM 13/14 scale minVol by the cube of the mesh's smallest
    // bounding-box span (meshCheck::checkMesh); `gmax` reduces the bounds
    // over the processors (none: this processor's).
    bool relativeMinVol = false;
    double (*gmax)(double) = nullptr;
};
Controls readControls(const io::Dictionary& dict, bool of13 = false);

// Cell faces in OpenFOAM's cells() order: owned faces, then neighbour
// faces, each ascending.
std::vector<std::vector<label>> cellFaces(const PolyMesh& mesh);

// Coupled (cyclic) boundary faces: checked like internal faces against the
// transformed centre and the volume of the cell across
// (syncTools::swapBoundaryCellPositions / swapBoundaryFaceList).
struct CoupledFaces {
    std::vector<char> coupled;  // per face
    std::vector<Vec3> neiCc;    // per face (coupled faces only)
    std::vector<double> neiVol;
    bool is(label f) const { return !coupled.empty() && coupled[static_cast<std::size_t>(f)]; }
};

// The checks with their log lines ("Checking faces in error :" and one line
// per active check); faces in error are flagged in `wrong` (size nFaces).
// Returns the number of faces flagged. The thresholds are printed left
// aligned in their fields (snappyHexMesh's Info stream has std::left set by
// then) or right aligned (`leftAligned` false, collapseEdges). `insertOrder`, when given, receives the
// flagged faces in the order the checks first flag them (OpenFOAM's hash-set
// insertion order).
label checkMesh(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<std::vector<label>>& cells,
                const Controls& c, const std::vector<label>& checkFaces,
                const std::vector<std::pair<label, label>>& baffles, std::vector<char>& wrong, std::string& log,
                std::vector<label>* insertOrder = nullptr, bool leftAligned = true,
                const CoupledFaces* coupled = nullptr);

// polyMeshTetDecomposition::findFaceBasePts with tolerance sqr(SMALL) on a
// mesh without coupled patches (-1 where no base point gives valid tets).
std::vector<label> faceBasePoints(const PolyMesh& mesh, const MeshGeometry& geo);
// The same with coupled boundary faces (flagged per boundary face) taking
// their shared base point with the cell centre across (nbrCc).
std::vector<label> faceBasePoints(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<char>& coupled,
                                  const std::vector<Vec3>& nbrCc);

// tetrahedron::quality() of (a, b, c, d).
double tetQualityOf(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d);

// polyMesh::pointInCell(p, cell, CELL_TETS) (tetrahedron::inside, SMALL).
// small: the tolerance on the unit normals (v2412 SMALL; OpenFOAM 13/14 use
// the machine epsilon).
bool pointInCellTets(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<std::vector<label>>& cells,
                     const std::vector<label>& basePts, label cell, const Vec3& p, double small = 1e-15);

// polyMesh::pointInCell(p, cell, FACE_DIAG_TRIS).
bool pointInCell(const PolyMesh& mesh, const std::vector<std::vector<label>>& cells, const std::vector<label>& basePts,
                 label cell, const Vec3& p);

// polyMesh::findCell(p, FACE_DIAG_TRIS): the nearest cell centre if p is
// inside it, else the first cell holding p; -1 if none.
label findCell(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<std::vector<label>>& cells,
               const std::vector<label>& basePts, const Vec3& p);

// fvSchemes geometry highAspectRatio (OpenFOAM v2006 and later,
// highAspectRatioFvGeometryScheme): the face and cell centres of `geo`
// (basic geometry) blended towards averages by the cells' aspect ratio,
// 0 at minAspect to 1 at maxAspect. `tool` refuses coupled patches.
void highAspectRatioGeometry(const PolyMesh& mesh, MeshGeometry& geo, scalar minAspect, scalar maxAspect,
                             const std::string& tool);

}  // namespace vela::utilities::quality
