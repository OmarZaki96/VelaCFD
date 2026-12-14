// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// A polyMesh from cell shapes (hex, prism, pyramid, tetrahedron) and
// boundary faces, as OpenFOAM v1912's polyMesh constructor from a shape
// mesh (polyMeshFromShapeMesh.C) builds it for the mesh converters:
//  - the faces of each cell come from its model (etc/cellModels: hex
//    x-min x-max y-min y-max z-min z-max, ...);
//  - cell by cell, the faces it shares with a higher-numbered cell are
//    found through the point-cell addressing (first point first, cells in
//    increasing order, the first equal face in the other cell) and added in
//    increasing order of that neighbour, oriented as the lower cell sees
//    them (outwards from the owner);
//  - then the faces of each given boundary patch, oriented as the cell
//    beside them sees them;
//  - then every face still unmatched, cell by cell, in a default patch
//    (dropped when empty).
#pragma once

#include <string>
#include <vector>

#include "vela/io/mesh_io.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

enum class CellModel { hex, prism, pyr, tet };

struct CellShape {
    CellModel model = CellModel::hex;
    std::vector<label> v;  // point labels in the model's order
};

// The faces of a shape, outwards, in the model's order.
std::vector<std::vector<label>> shapeFaces(const CellShape& c);

// cellModel::centre: pyramids on the faces from the vertex average,
// volume-weighted.
Vec3 shapeCentre(const CellShape& c, const std::vector<Vec3>& points);

// face::areaNormal and face::centre (central triangle decomposition).
Vec3 faceAreaNormal(const std::vector<label>& f, const std::vector<Vec3>& points);
Vec3 faceCentre(const std::vector<label>& f, const std::vector<Vec3>& points);

struct ShapePatch {
    std::string name;
    std::string type = "patch";
    std::string physicalType;  // written when not empty
    std::vector<std::vector<label>> faces;
};

// Builds the mesh; patches with no faces stay (as OpenFOAM keeps them). The
// default patch (name/type) is appended when unmatched faces remain.
// extras->patches gets one entry per patch.
PolyMesh shapeMesh(const std::vector<Vec3>& points, const std::vector<CellShape>& cells,
                   const std::vector<ShapePatch>& patches, const std::string& defaultName,
                   const std::string& defaultType, io::MeshExtras* extras);

// face::compare != 0 (OpenFOAM's face ==): the same cyclic sequence, in
// either direction.
bool sameFace(const std::vector<label>& a, const std::vector<label>& b);

// repatchPolyTopoChanger + polyTopoChange: internal faces kept, boundary
// faces regrouped by their new patch (facePatch: one entry per boundary
// face, indexes into patches) in face order, points no face uses dropped
// (the rest keep their order). The last patch is dropped when empty and
// dropEmptyLast is set; other patches stay even when empty.
PolyMesh repatchBoundary(const PolyMesh& mesh, const std::vector<label>& facePatch, const std::vector<Patch>& patches,
                         bool dropEmptyLast);

// polyMesh::removeFiles: the mesh files and the sets directory.
void removeMeshFiles(const std::string& polyMeshDir);

// A cellSet/faceSet file in <setsDir> (labels sorted, as topoSet writes
// them); location is the polyMesh directory relative to the case.
void writeMeshSet(const std::string& setsDir, const char* cls, const std::string& name, std::vector<label> labels,
                  io::WriteOptions o, const std::string& location);

}  // namespace vela::utilities
