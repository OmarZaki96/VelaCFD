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
    // The case directory's name (OpenFOAM's default surfaceName of
    // searchableSurfaceToCell, shown in its log line).
    std::string caseName;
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

// The log line of a source applied with action subtract ("Adding ..." ->
// "Removing ...", with OpenFOAM's wording quirks).
std::string removingMessage(const std::string& type, std::string line);
// The OpenFOAM v2412 wording of a source message (one or more lines).
// Raw lines a source left to print after its message (v2412 warnings).
std::string takeAfterMessage();

std::string esi2412Message(std::string line);
// OpenFOAM 13 wording of the same messages (topoSet and setFields).
std::string foundation13Message(std::string line);

// Zone-set sources: setToCellZone, setToFaceZone, setsToFaceZone,
// faceZoneToFaceZone and setToPointZone (dictionary keys as topoSetDict
// spells them). Marks `selected` and, for face zones, the orientation of
// each face in `flip`; faces already in the zone (`current`) keep their
// orientation. `warnings` receives OpenFOAM's warnings (setsToFaceZone
// faces whose orientation the cell set leaves undetermined).
bool isZoneSource(const std::string& type);
// `order` (setsToFaceZone): the faces in the order the source walks them.
std::string applyZoneSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx, SetKind kind,
                            bool subtract, const std::vector<char>& current, std::vector<char>& selected,
                            std::vector<char>& flip, std::vector<std::string>* warnings = nullptr,
                            std::vector<label>* order = nullptr);

// OpenFOAM's short number format (6 significant digits) for log lines.
std::string formatNumber(double v);
// Digits formatNumber prints (OpenFOAM's Info takes the controlDict
// writePrecision; 6 by default).
void setFormatNumberPrecision(int digits);
std::string formatVector(const Vec3& v);

}  // namespace vela::utilities
