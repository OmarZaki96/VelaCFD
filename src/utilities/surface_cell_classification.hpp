// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's cellClassification of mesh cells against a closed
// triangulated surface (selectCells, snappyRefineMesh):
//  - a face is cut when one of its edges meets the surface (findLineAny in
//    triSurfaceSearch's octree) or a surface edge pierces it (the face's
//    centre-fan triangles); the owner and neighbour of a cut face are cut;
//  - the cells holding the outsidePoints are outside, and outside spreads
//    across faces to every cell that is not cut; the rest is inside.
// Surface edges meeting a mesh face at a face (or centre-fan) edge or
// ending on it, and locations on a cell face, are refused (to round-off).
// Double precision only.
#pragma once

#include <ostream>
#include <string>
#include <vector>

#include "tri_surface_io.hpp"
#include "vela/core/config.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

namespace cellclass {
constexpr int NOTSET = 0, INSIDE = 1, OUTSIDE = 2, CUT = 3;
}

// Cell and point connectivity plus face geometry used by the
// classification and by its callers.
struct ClassifierMesh {
    explicit ClassifierMesh(const PolyMesh& m);
    const PolyMesh& mesh;
    std::vector<std::vector<label>> cellFaces;   // owned faces, then neighbour faces, ascending
    std::vector<std::vector<label>> pointCells;  // ascending
    std::vector<Vec3> faceCentre, faceArea;
    // meshSearch::findCell (linear, face planes): the first cell holding
    // the location, -1 if none; locations on a cell face are refused.
    label findCell(const Vec3& p, const char* tool) const;
    // MeshWave<cellInfo>: `type` spreads from the seed faces across faces
    // into cells whose type is NOTSET (CUT cells block it).
    void flood(std::vector<int>& info, const std::vector<label>& seedFaces, int type) const;
};

// "(x y z)" at 6 significant digits.
std::string vecText6(const Vec3& v);

// cellClassification: per cell INSIDE, OUTSIDE or CUT. Every outsidePoint
// must lie in a cell (callers check that first).
std::vector<int> classifyCells(const ClassifierMesh& cm, const TriSurfaceData& surf,
                               const std::vector<Vec3>& outsidePts, const char* tool);

}  // namespace vela::utilities
