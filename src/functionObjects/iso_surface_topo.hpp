// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Iso-surfaces as OpenFOAM v2412's topological algorithm builds them (its
// default for the cuttingPlane, isoSurface and distanceSurface samplers):
// marching tetrahedra over the decomposition of each cell into face-
// triangle/cell-centre tets (tet cells used as they are), cut points
// optionally snapped to an edge end lying within 1% of the edge, and then,
// unless the filter is none, the triangles of each cell merged into the
// polygons bounded by their outer edge loops (diagcell also drops the
// points cut on face diagonals).
#pragma once

#include <array>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::functionObjects {

enum class TopoFilter { none, cell, diagcell, partial, full, clean };

// The regularise entry of the v2412 iso samplers: a switch (true: the
// sampler's default, false: none) or a filter name; deflt when absent.
// Throws on an unknown name.
TopoFilter topoFilter(const std::string& regularise, bool present, TopoFilter deflt);

struct TopoIsoSurface {
    std::vector<Vec3> points;
    std::vector<label> offsets{0};  // polygon offsets into conn (size nFaces + 1)
    std::vector<label> conn;
    std::vector<label> cells;  // per face: the cell it cuts
    // Per point: the two cut-edge ends (mesh points, or nPoints + cell for
    // a cell centre); equal ends for a point snapped to a mesh point or
    // cell centre. A point's value is s v1 + (1 - s) v0 along its edge.
    std::vector<std::pair<label, label>> pointToVerts;
};

// cellValues/pointValues: the iso field at the cell centres and mesh
// points; blockedCells (empty or one entry per cell) are never cut;
// ignoreBoundaryFaces (empty or one entry per boundary face) are left out
// of the decomposition (OpenFOAM: the faces of cyclicACMI patches).
// tetBasePts: per face, the vertex its triangles fan from (-1: vertex 0).
TopoIsoSurface isoSurfaceTopo(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                              const std::vector<label>& tetBasePts, const std::vector<double>& cellValues,
                              const std::vector<double>& pointValues, double iso, TopoFilter filter, bool snap,
                              const std::vector<char>& blockedCells, const std::vector<char>& ignoreBoundaryFaces);

// v2412 sampledCuttingPlane (isoMethod topo): the iso-surfaces at the
// `offsets` (default 0) of the signed distance to the plane through `point`
// with unit `normal`, at the cell centres and mesh points, read from the
// sampler's dictionary d (regularise, default diagcell; snap; bounds:
// cells whose centre is outside are blocked), joined in offset order.
// Each processor of a decomposed run cuts its own cells (allowParallel,
// with the mesh's processor patches `procs`: v2412 cuts the same faces,
// with tetBasePointsParallel; refused with the clean filter, whose
// protected boundary points would include processor faces).
// Refuses cyclicACMI patches, cellZones and average.
TopoIsoSurface topoCuttingPlane(const PolyMesh& mesh, const MeshGeometry& geo, const io::Dictionary& d,
                                const Vec3& point, const Vec3& normal, bool allowParallel = false,
                                const std::vector<parallel::ProcessorPatch>* procs = nullptr);

// v2412 polyMeshTetDecomposition::findFaceBasePts of a decomposed mesh:
// tetBasePointsOF13, except on processor faces, where the owner side
// (the lower rank) picks the first vertex whose tets with both cells
// (`geo` holding the neighbour cell centre as the processor face centre,
// as cutGeometry) pass, and the other side takes the same vertex of its
// reversed face (f.size() - b, 0 and -1 kept). Collective.
std::vector<label> tetBasePointsParallel(const PolyMesh& mesh, const MeshGeometry& geo,
                                         const std::vector<parallel::ProcessorPatch>& procs);

// The value at each surface point of a field with values `cells` and
// `points`, as v2412's isoSurfaceTopo::interpolate.
template <class T>
std::vector<T> interpolateTopo(const TopoIsoSurface& s, label nMeshPoints, const std::vector<double>& cellValues,
                               const std::vector<double>& pointValues, double iso, const std::vector<T>& cells,
                               const std::vector<T>& points);

// OpenFOAM's face::centre and face::areaNormal of a polygon (triangles
// directly; otherwise the fan around the point average).
inline Vec3 foamFaceCentre(const std::vector<Vec3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return (p[0] + p[1] + p[2]) * scalar(1.0 / 3.0);
    Vec3 c{};
    for (const Vec3& x : p) c = c + x;
    c = c / static_cast<scalar>(n);
    double sumA = 0;
    Vec3 sumAc{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& next = p[(i + 1) % n];
        const Vec3 ttc = p[i] + next + c;
        const scalar ta = mag(cross(p[i] - c, next - c));
        sumA += ta;
        sumAc = sumAc + ta * ttc;
    }
    return sumA > 1e-300 ? sumAc / static_cast<scalar>(3.0 * sumA) : c;
}
inline Vec3 foamFaceAreaNormal(const std::vector<Vec3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
    Vec3 c{};
    for (const Vec3& x : p) c = c + x;
    c = c / static_cast<scalar>(n);
    Vec3 a{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& next = p[(i + 1) % n];
        a = a + scalar(0.5) * cross(next - p[i], c - p[i]);
    }
    return a;
}

}  // namespace vela::functionObjects
