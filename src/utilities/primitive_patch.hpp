// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The addressing OpenFOAM v1912's PrimitivePatch derives from a list of
// faces, numbered the same way (utilities whose output depends on it:
// faceAgglomerate, viewFactorsGen):
//  - local points in order of first use in the faces;
//  - edges face by face: a face's not yet numbered edges that it shares
//    with higher faces, by their lowest such face (ties: face edge order),
//    oriented as in the face; then every open edge, face by face;
//  - edgeFaces: the lower face, then its neighbours ascending; faceFaces in
//    the order the pairs are found (duplicates kept); pointEdges ascending;
//  - edge loops walk the open edges from the lowest unvisited one.
#pragma once

#include <array>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities {

using PPoint = std::array<double, 3>;

struct PrimitivePatch {
    std::vector<label> meshPoints;               // local -> input point label
    std::vector<std::vector<label>> localFaces;  // in local point labels
    std::vector<std::array<label, 2>> edges;
    label nInternalEdges = 0;
    std::vector<std::vector<label>> edgeFaces, faceEdges, faceFaces, pointEdges;

    // `faces` hold labels of some point list (only their order matters here).
    // withFaceFaces false leaves faceFaces empty (less memory on large
    // surfaces).
    explicit PrimitivePatch(const std::vector<std::vector<label>>& faces, bool withFaceFaces = true);
    std::size_t nPoints() const { return meshPoints.size(); }
    bool isInternalEdge(std::size_t e) const { return static_cast<label>(e) < nInternalEdges; }
    // Boundary loops in local point labels.
    std::vector<std::vector<label>> edgeLoops() const;
};

// face::areaNormal / unitNormal / centre and primitiveMesh's face centre
// and area, op for op.
PPoint faceAreaNormal(const std::vector<label>& f, const std::vector<PPoint>& p);
PPoint faceUnitNormal(const std::vector<label>& f, const std::vector<PPoint>& p);
PPoint faceCentreOf(const std::vector<label>& f, const std::vector<PPoint>& p);
void meshFaceCentreArea(const std::vector<label>& f, const std::vector<PPoint>& p, PPoint& centre, PPoint& area);
// OpenFOAM's face::triangles (split at the most concave corner, recursively).
void faceTriangles(const std::vector<label>& f, const std::vector<PPoint>& p, std::vector<std::array<label, 3>>& out);

// <polyMeshDir>/points as doubles (ASCII or binary).
std::vector<PPoint> readMeshPointsDouble(const std::string& polyMeshDir);
// Coupled patch types (cyclic*, processor*).
bool isCoupledPatchType(const std::string& type);
// An ASCII labelListList file (e.g. finalAgglom).
std::vector<std::vector<label>> readLabelListListFile(const std::string& path);
// OpenFOAM List output of one inner list: "N{x}" when more than one entry
// and all equal, "N(a b ..)" up to 10 entries, else one entry per line.
// (v1912Layout: OpenFOAM v1912's blank lines around a multi-line list.)
void appendInnerList(std::string& out, const std::vector<label>& v, bool v1912Layout = false);
void appendInnerList(std::string& out, const std::vector<double>& v, int precision, bool v1912Layout = false);

// A v2412 meshPoint point patch entry of a pointMesh/boundary file: its
// points and (constraint count, direction)s in List writeEntry form
// (`binary`: as a binary stream writes them).
std::string meshPointPatchText(const std::string& name, const std::vector<label>& pts,
                               const std::vector<std::pair<int, PPoint>>& cons, int precision, bool binary = false);

}  // namespace vela::utilities
