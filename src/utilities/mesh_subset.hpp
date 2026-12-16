// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// A mesh made of some cells of another one, with its fields, as OpenFOAM's
// subsetMesh and splitMeshRegions write them. The caller chooses the faces
// and patches; finishSubset builds the points, the mesh and the zones, and
// subsetField maps a volume field.
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

struct SubsetFace {
    label orig;  // face of the original mesh
    bool flip;   // exposed face whose kept cell was the neighbour
};

struct SubsetPatch {
    Patch patch;              // start and size in the new mesh
    io::PatchInfo info;       // written to the boundary file
    int orig = -1;            // original patch, -1 for a new one
    label firstExposed = -1;  // new face where exposed faces start, -1 if none
};

struct MeshSubset {
    std::vector<label> cellMap;     // new cell -> original
    std::vector<label> newCell;     // original cell -> new, -1 if not kept
    std::vector<SubsetFace> faces;  // internal faces first, then patch by patch
    label nInternal = 0;
    std::vector<SubsetPatch> patches;
    // Filled by finishSubset.
    std::vector<label> pointMap, newPoint;
    std::map<label, std::pair<label, bool>> faceBack;  // original face -> new face, flipped
    PolyMesh mesh;
    io::MeshExtras extras;
};

// Cells of `keep` in original order and the internal faces between them.
void subsetCells(const PolyMesh& mesh, const std::vector<char>& keep, MeshSubset& sub);
// Points (the used ones, in original order), the mesh and the zones.
void finishSubset(const PolyMesh& mesh, const io::MeshExtras& extras, MeshSubset& sub);

// The field `f` (read on `mesh`) on the subset. Patch value lists take the
// kept cell's value on exposed faces; new patches are `empty`, or
// `calculated` with value 0 when `newPatchesCalculated`. Patch fields are
// first put in the form OpenFOAM writes them (`libNames`: controlDict libs).
// `mapperWarnings`: print OpenFOAM's "mapper does not map all values"
// warnings for patches that gain exposed faces.
io::FieldData subsetField(const io::FieldData& f, const PolyMesh& mesh, const MeshSubset& sub, const std::string& path,
                          const io::WriteOptions& wo, const char* tool, bool newPatchesCalculated,
                          const std::vector<std::string>& libNames = {}, bool mapperWarnings = false);

}  // namespace vela::utilities
