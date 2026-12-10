// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reader of ASCII Fluent mesh files shared by fluentMeshToFoam and
// fluent3DMeshToFoam (their v1912 lexers read the same sections): sections
// are "(<index>" at the top level. 2 = grid dimension; 10/13/12 =
// points/faces/cells, whose header "(0 1 n ...)" declares the count and
// "(zone start end type [elementType|ND])" opens a group (hexadecimal);
// 39/45 = zone names "(id type name)" with a DECIMAL id (hexadecimal for
// Cubit files); everything else is skipped by bracket counting. Faces are
// "[n] v0 v1 .. c0 c1" lines: the first cell read is OpenFOAM's
// neighbour, the second its owner (-1 on the boundary). Binary sections
// (20xx, 30xx) are refused.
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities::fluent {

using Face = std::vector<label>;

struct ReadOptions {
    std::string tool;             // for messages and refusals
    bool polygons = false;        // faces of more than 4 points (element type 5)
    bool hexZoneIds = false;      // Cubit: hexadecimal ids in sections 39/45
    bool refuseFaceTree = false;  // refuse hanging-node face trees (section 59)
};

struct Group {
    label zone = 0, start = 0, end = 0;
};

struct Fluent {
    label dim = 0;
    std::vector<Vec3> points;
    std::vector<Face> faces;
    std::vector<label> owner, neighbour;
    std::vector<label> cellType;
    std::vector<Group> faceGroups, cellGroups;
    std::map<label, std::pair<std::string, std::string>> zones;  // id -> (type, name)
};

Fluent readFluent(const std::string& file, const ReadOptions& opt);

}  // namespace vela::utilities::fluent
