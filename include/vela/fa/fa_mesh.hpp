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
//
// Decomposed runs (decomposePar writes processor<N>/constant/faMesh with
// "processor" faPatches) couple the processors through those patches as
// v1912's processorFaPatch does: point normals are summed across them,
// their edges take the neighbouring face's centre and normal, and their
// weights and delta coefficients come from the neighbour's edge geometry.
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/fa/fa_math.hpp"
#include "vela/io/writer.hpp"

namespace vela::fa {

struct FaPatch {
    std::string name, type;
    std::vector<label> edgeLabels;  // PrimitivePatch edge labels (as in faBoundary)
    label ngbPolyPatchIndex = -1;
    label start = 0;                       // first edge of the patch in the faMesh edge numbering
    int myProcNo = -1, neighbProcNo = -1;  // processor patches
    label size() const { return static_cast<label>(edgeLabels.size()); }
    bool processor() const { return type == "processor"; }
};

// The case's own directory: in a decomposed run the parent of processorN/,
// where system/ and the case-wide constant/ dictionaries are.
std::string caseRoot(const std::string& dataDir);

class FaMesh {
public:
    // `meshPointCoords`: the volume mesh's points; `areaFaces`: the vertex
    // lists (volume mesh point labels) of the volume mesh faces `faceLabels`.
    // `emptyEdges`: accept empty patches that hold edges (2-D area meshes;
    // only checkFaMesh, the operators have no empty-patch handling).
    // `polySharedPoints`: volume mesh points shared by more than two
    // processors (decomposed runs; their point normals are summed over all
    // processors instead of across processor patches).
    FaMesh(const std::vector<P3>& meshPointCoords, const std::vector<std::vector<label>>& areaFaces,
           std::vector<label> faceLabels, std::vector<FaPatch> patches, bool emptyEdges = false,
           const std::vector<char>* polySharedPoints = nullptr);
    // Reads <case>/constant/faMesh/{faceLabels,faBoundary} (v2412 cases:
    // constant/finite-area/faMesh) for the mesh in <case>/constant/polyMesh.
    // `area`: a named area mesh (v2606 multi-area cases,
    // constant/finite-area/<area>/faMesh); empty or "region0" for the
    // default one.
    static FaMesh read(const std::string& caseDir, bool emptyEdges = false, const std::string& area = "");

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
    // identity on non-coupled boundary edges).
    std::vector<std::array<T33, 3>> transforms;
    // Processor patches: per edge, 1 on processor edges; the neighbouring
    // face's centre and unit normal and the boundary lPN (1/the patch's
    // makeDeltaCoeffs), set on processor edges only.
    std::vector<char> procEdge;
    std::vector<P3> nbrCf, nbrNf;
    std::vector<double> procLPN;
    bool hasProcessorPatches() const { return hasProc_; }
    bool coupled(std::size_t e) const { return hasProc_ && procEdge[e] != 0; }
    // Values of the neighbouring faces across the processor edges: one entry
    // per edge (others left zero), from each processor's face values (the
    // owner faces of its processor edges are sent). Collective.
    std::vector<double> neighbourValues(const std::vector<double>& faceValues) const;
    std::vector<P3> neighbourValues(const std::vector<P3>& faceValues) const;
    // The same for values given per processor edge (nEdges entries, read on
    // processor edges): the neighbour's value of the matching edge.
    std::vector<P3> neighbourEdgeValues(const std::vector<P3>& edgeValues) const;
    bool orthogonal() const { return corrVecs.empty(); }
    // The solver's addressing of this mesh (built at the first solve, kept
    // while owner/neighbour stay the same); see fa_operators.cpp.
    struct SolveCache;
    std::shared_ptr<SolveCache>& solveCache() const { return solveCache_; }
    bool skew() const { return !skewCorr.empty(); }

private:
    mutable std::shared_ptr<SolveCache> solveCache_;
    label nInternalEdges_ = 0;
    bool hasProc_ = false;
    std::vector<char> sharedPoint_;  // per local point (decomposed runs)
    void calcPointNormals();
    void syncPointNormals();
    void calcGeometry();
    void exchangeBytes(const void* send, void* recv, std::size_t bytesPerEdge) const;
};

// Reads constant/faMesh/faceLabels.
std::vector<label> readFaceLabels(const std::string& path);
// Reads constant/faMesh/faBoundary (start offsets left 0).
std::vector<FaPatch> readFaBoundary(const std::string& path);
// Writes faceLabels and faBoundary as OpenFOAM's faMesh::write does
// (`location` in the headers): v1912's patch entries, or v2412's (`v2412`:
// inGroups of the constraint types, ngbPolyPatchIndex before edgeLabels).
void writeFaMeshFiles(const std::string& faMeshDir, const std::vector<label>& faceLabels,
                      const std::vector<FaPatch>& patches, const std::string& location = "constant/faMesh",
                      bool v2412 = false, const io::WriteOptions& opts = {});

// Reductions over the processes of a decomposed run, in double precision
// whatever vela::scalar is (rank-order sums, so the result is
// deterministic); the local value when not decomposed.
double reduceSum(double local);
double reduceMax(double local);
double reduceMin(double local);

}  // namespace vela::fa
