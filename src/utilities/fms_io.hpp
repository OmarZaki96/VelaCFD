// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cfMesh's FMS surface format: patches (name type), points, labelled
// triangles, feature edges and point/face/edge subsets, written as
// OpenFOAM v2412 writes it.
#pragma once

#include <array>
#include <string>
#include <vector>

#include "tri_surface_io.hpp"

namespace vela::utilities {

struct FmsSurface {
    TriSurfaceData surface;               // regionNames = patch names
    std::vector<std::string> patchTypes;  // one per patch
    std::vector<std::array<int, 2>> featureEdges;
};

// Reads an .fms file; subsets are refused (none of the tools reads them).
FmsSurface readFms(const std::string& path, const char* tool);
// The FMS text (no subsets), as v2412's triSurf::writeToFMS writes it.
std::string fmsText(const FmsSurface& s);

// A surface file as v2412's triSurface reads it for surfaceToFMS: STL points
// merged as Foam::mergePoints merges them, numbered by first appearance,
// faces in file order.
TriSurfaceData readSurfaceV2412(const std::string& path, const char* tool);

}  // namespace vela::utilities
