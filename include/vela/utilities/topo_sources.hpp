// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// topoSet sources (boxToCell, patchToFace, ...): select cells or faces of a
// mesh from a source dictionary, as OpenFOAM's setFields and topoSet do.
#pragma once

#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

enum class SetKind { cell, face, point };

// Everything a source may need about the case.
struct TopoContext {
    const PolyMesh* mesh = nullptr;
    const io::MeshExtras* extras = nullptr;
    const MeshGeometry* geometry = nullptr;
    std::string polyMeshDir;  // sets are read from <polyMeshDir>/sets/<name>
    std::string timeDir;      // fieldToCell reads <timeDir>/<field>
    // The cell centres box/rotatedBox/sphere/cylinder sources test, when
    // they are not geometry->cellCentres: OpenFOAM v2412 moves them with a
    // source's solidBodyMotionFunction (fvOptions selectionMode geometric).
    const std::vector<Vec3>* cellCentres = nullptr;
};

// Kind of set a source type adds to; throws an UnsupportedError naming the
// supported sources if `type` is not one of them.
SetKind topoSourceKind(const std::string& type);

// Source types this module implements.
std::vector<std::string> supportedTopoSources();

// Mark the cells (faces, points) the source selects in `selected` (sized
// nCells, nFaces or nPoints). Returns the log line OpenFOAM prints for the source,
// without indentation, e.g. "Adding cells with centre within boxes ...".
std::string applyTopoSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx,
                            std::vector<char>& selected);

// OpenFOAM's short number format (6 significant digits) for log lines.
std::string formatNumber(double v);
std::string formatVector(const Vec3& v);

}  // namespace vela::utilities
