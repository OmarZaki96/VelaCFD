// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reading and writing OpenFOAM constant/polyMesh directories.
//
// Reads points, faces (faceList or faceCompactList), owner, neighbour and
// boundary in ASCII or binary, optionally gzip-compressed, plus cellZones /
// faceZones / pointZones when present. The result is a vela::PolyMesh: CSR
// face-vertex arrays and flat owner/neighbour arrays, ready to be turned into
// the GPU structure-of-arrays FvMesh.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {

// Everything in a boundary file entry beyond name/type/start/size.
struct PatchInfo {
    std::string name;
    std::string type;
    std::vector<std::string> groups;  // inGroups, plus the type for constraint patches
    Dictionary dict;                  // full entry (neighbourPatch, transform, ...)
    // An OpenFOAM 13 non-conformal couple's original patch run as cyclicAMI:
    // its fields take the cyclicAMI condition whatever the field files give.
    bool nonConformalAsAMI = false;
    // Made by a utility (OpenFOAM constructs it, not reads it): v2412's
    // read-time groups (mappedPatch) are not added.
    bool constructed = false;
    // OpenFOAM 13's polyMesh::readUpdate with the same patch names and types:
    // each patch is assigned a bare polyPatch, so it is written without
    // inGroups and physicalType (its own entries stay).
    bool groupsCleared = false;
};

struct Zone {
    std::string name;
    std::string type;  // cellZone, faceZone, pointZone
    std::vector<label> labels;
    std::vector<bool> flipMap;  // faceZone only
    // faceZone: false when the zone has no orientation (OpenFOAM 13 writes
    // and reads it without a flipMap).
    bool oriented = true;
};

// Data from polyMesh that is not part of the topology itself.
struct MeshExtras {
    std::vector<PatchInfo> patches;  // same order as PolyMesh::patches
    std::vector<Zone> cellZones;
    std::vector<Zone> faceZones;
    std::vector<Zone> pointZones;
    bool binary = false;  // format of the points file
    // OpenFOAM 13 writes the compact "nPoints:N  nCells:N" note after a
    // polyTopoChange (e.g. blockMesh ordering cyclic faces).
    bool topoChangeNote = false;
};

// Path of the polyMesh directory: <case>/constant[/<region>]/polyMesh.
std::string polyMeshDir(const std::string& caseDir, const std::string& region = "");
// The polyMesh directory OpenFOAM reads at `startTime` (its faces instance):
// the latest time directory not after startTime whose polyMesh has faces
// (PDRMesh -overwrite and other utilities write the mesh there), else
// constant/[region]/polyMesh. An empty startTime gives the latter.
std::string meshInstanceDir(const std::string& caseDir, const std::string& region, const std::string& startTime);
// The instance (time name or "constant") of a polyMesh directory found by
// meshInstanceDir.
std::string meshInstanceName(const std::string& caseDir, const std::string& meshDir);

// Read a polyMesh directory. Validates the topology (PolyMesh::validate)
// unless `validate` is false.
PolyMesh readPolyMesh(const std::string& polyMeshDirectory, MeshExtras* extras = nullptr, bool validate = true);

// Read a points file (a polyMesh's, or a moving mesh's <time>/polyMesh/points);
// binary, if given, is set to whether the file was binary.
std::vector<Vec3> readPoints(const std::string& path, bool* binary = nullptr);
// Read a faces file (faceList or faceCompactList, ASCII or binary, .gz too)
// as offsets (size nFaces+1) and vertices.
void readFaces(const std::string& path, std::vector<label>& offsets, std::vector<label>& vertices);

// Read a cellSet/faceSet/pointSet file (constant/polyMesh/sets/<name>).
std::vector<label> readSetLabels(const std::string& path);

// Read a file laid out as "N ( name { ... } name { ... } )" after its
// header (boundary and zone files, constant/polyMesh/meshModifiers,
// faMesh/faBoundary).
std::vector<std::pair<std::string, Dictionary>> readNamedDictListFile(const std::string& path);

// Whether readBoundary runs OpenFOAM 13 non-conformal couples as cyclicAMI
// pairs of their original patches (the default, for the solvers). Utilities
// that keep the couples as written (decomposePar) turn it off around their
// reads; the setting is per thread.
void setNonConformalAsAMI(bool on);
// Static solvers (potentialFoam) read a case whose dynamicMeshDict moves
// the mesh as a static mesh: its non-conformal couples are stitched (as
// OpenFOAM 13/14 do), not coupled as cyclicAMI pairs. Thread-local.
void setStaticMeshRead(bool on);
bool nonConformalAsAMIEnabled();
// constant/polyMesh/pointMesh/boundary (OpenFOAM v2412): the point
// patches, in file order. Patches of the polyMesh carry only their
// dictionary; meshPoint patches also their points and pointConstraints
// (number of constraints, direction).
struct PointBoundaryPatch {
    std::string name;
    Dictionary dict;
    bool meshPoint = false;
    std::vector<label> meshPoints;
    std::vector<std::pair<label, Vec3>> constraints;
};
std::vector<PointBoundaryPatch> readPointMeshBoundary(const std::string& path);
// Writes it in v2412 layout (class pointBoundaryMesh).
void writePointMeshBoundary(const std::string& path, const std::vector<PointBoundaryPatch>& patches,
                            const WriteOptions& opts);
// A List<label> entry (N(a b c), N{a} or a compound) and a
// List<pointConstraint> entry (N((n (x y z)) ...) or N{(n (x y z))}).
std::vector<label> parseLabelList(const TokenList& tokens, const std::string& where);
std::vector<std::pair<label, Vec3>> parsePointConstraints(const TokenList& tokens, const std::string& where);

// Whether a cyclicAMI patch written with v2412's createAMIFaces (split
// faces) may be read: as its faces only (PatchCoupling::amiSplitRead,
// srcSize/tgtSize kept, no partners), for reconstructPar. Off by default:
// the solvers refuse such meshes. Per thread.
void setReadSplitAmiFaces(bool on);

// Read only the boundary file.
std::vector<PatchInfo> readBoundary(const std::string& polyMeshDirectory, std::vector<Patch>* patches = nullptr);

// Write a polyMesh directory (points, faces, owner, neighbour, boundary and
// any zones in `extras`). Faces are written as faceList in ASCII and
// faceCompactList in binary, like OpenFOAM.
// `location` goes into the file headers (e.g. "1/polyMesh" for a mesh
// written into a time directory).
// A patch's boundary-file entry (without its name) as OpenFOAM writes it.
Dictionary writtenPatchDict(const Patch& p, const PatchInfo* info, int precision = 6);

void writePolyMesh(const PolyMesh& mesh, const std::string& polyMeshDirectory, const WriteOptions& opts = {},
                   const MeshExtras* extras = nullptr, const std::string& location = "constant/polyMesh");

// Write only the points file into `polyMeshDirectory` (a moving mesh's
// <time>/polyMesh/points); `location` goes into the header.
// (`object`: the file name, points0 for a motion solver's initial points.)
void writePoints(const std::vector<Vec3>& points, const std::string& polyMeshDirectory, const std::string& location,
                 const WriteOptions& opts = {}, const std::string& object = "points");

// Write a cellZones / faceZones / pointZones file (labelsKey cellLabels,
// faceLabels or pointLabels). `foundation`: OpenFOAM 13's form (no `type`
// entry, no flipMap for a face zone without orientation).
void writeZones(const std::vector<Zone>& zones, const std::string& path, const char* className, const char* labelsKey,
                const WriteOptions& opts = {}, const std::string& location = "constant/polyMesh",
                bool foundation = false);

// True for patch types OpenFOAM treats as constraint types (empty, cyclic,
// symmetryPlane, wedge, processor, ...).
bool isConstraintPatchType(const std::string& type);

}  // namespace vela::io
