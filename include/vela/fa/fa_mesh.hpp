// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Finite-area mesh (OpenFOAM v1912's faMesh): a surface mesh made of
// boundary faces of the volume mesh (constant/faMesh/faceLabels), its edges
// numbered as OpenFOAM numbers them (the PrimitivePatch's internal edges,
// then the boundary edges patch by patch in the order of faBoundary's
// edgeLabels), and the geometry the finite-area operators use: face areas,
// centres and unit normals, edge centres, edge length vectors Le (in the
// surface, normal to the edge, pointing out of the owner), point and edge
// normals, interpolation weights, delta coefficients, non-orthogonal and
// skew correction vectors and the edge transformation tensors that rotate
// vectors between face and edge frames. Host-side, double precision, each
// quantity computed operation for operation as v1912 does.
#pragma once

#include <array>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/fa/fa_math.hpp"

namespace vela::fa {

struct FaPatch {
    std::string name, type;
    std::vector<label> edgeLabels;  // PrimitivePatch edge labels (as in faBoundary)
    label ngbPolyPatchIndex = -1;
    label start = 0;  // first edge of the patch in the faMesh edge numbering
    label size() const { return static_cast<label>(edgeLabels.size()); }
};

class FaMesh {
public:
    // `meshPointCoords`: the volume mesh's points; `areaFaces`: the vertex
    // lists (volume mesh point labels) of the volume mesh faces `faceLabels`.
    // `emptyEdges`: accept empty patches that hold edges (2-D area meshes;
    // only checkFaMesh, the operators have no empty-patch handling).
    FaMesh(const std::vector<P3>& meshPointCoords, const std::vector<std::vector<label>>& areaFaces,
           std::vector<label> faceLabels, std::vector<FaPatch> patches, bool emptyEdges = false);
    // Reads <case>/constant/faMesh/{faceLabels,faBoundary} for the mesh in
    // <case>/constant/polyMesh.
    static FaMesh read(const std::string& caseDir, bool emptyEdges = false);

    label nFaces() const { return static_cast<label>(faces.size()); }
    label nEdges() const { return static_cast<label>(edges.size()); }
    label nInternalEdges() const { return nInternalEdges_; }
    label nBoundaryEdges() const { return nEdges() - nInternalEdges_; }
    label nPoints() const { return static_cast<label>(points.size()); }
    // Name lookup; -1 when missing.
    label findPatch(const std::string& name) const;

    std::vector<label> faceLabels;
    std::vector<label> meshPoints;          // local point -> volume mesh point
    std::vector<P3> points;                 // local points
    std::vector<std::vector<label>> faces;  // in local points
    std::vector<std::array<label, 2>> edges;
    std::vector<label> owner, neighbour;  // neighbour: internal edges only
    std::vector<FaPatch> patches;
    std::vector<std::array<label, 2>> ppEdges;  // PrimitivePatch edges (before reordering)
    label nPpInternalEdges = 0;
    std::vector<std::vector<label>> pointFaces;  // ascending

    // Geometry. Edge quantities have nEdges entries (internal edges, then
    // the patches' edges in patch order).
    std::vector<double> S;      // face areas
    std::vector<P3> Cf, Nf;     // face centres, unit normals
    std::vector<P3> Ce;         // edge centres
    std::vector<double> magLe;  // edge lengths
    std::vector<P3> Le;         // edge length vectors
    std::vector<P3> Ne;         // edge normals
    std::vector<P3> pointNormals;
    std::vector<double> weights;      // owner weight (1 on boundary edges)
    std::vector<double> lPN;          // owner-neighbour distance (internal edges)
    std::vector<double> deltaCoeffs;  // 1/distance
    std::vector<P3> corrVecs;         // non-orthogonal correction (empty when orthogonal)
    std::vector<P3> skewCorr;         // skew correction (empty when not skew)
    // Per edge: Te (edge frame), TP (owner frame), TN (neighbour frame,
    // identity on boundary edges).
    std::vector<std::array<T33, 3>> transforms;
    bool orthogonal() const { return corrVecs.empty(); }
    bool skew() const { return !skewCorr.empty(); }

private:
    label nInternalEdges_ = 0;
    void calcPointNormals();
    void calcGeometry();
};

// Reads constant/faMesh/faceLabels.
std::vector<label> readFaceLabels(const std::string& path);
// Reads constant/faMesh/faBoundary (start offsets left 0).
std::vector<FaPatch> readFaBoundary(const std::string& path);
// Writes faceLabels and faBoundary as OpenFOAM v1912's faMesh::write does.
void writeFaMeshFiles(const std::string& faMeshDir, const std::vector<label>& faceLabels,
                      const std::vector<FaPatch>& patches);

}  // namespace vela::fa
