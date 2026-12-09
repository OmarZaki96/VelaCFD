// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Triangulated surfaces read as OpenFOAM v1912's triSurface reads them:
//  - OBJ: coordinates read as long double then rounded to double; each
//    "g" group is a region ("o" is ignored); faces stably sorted by
//    region; only triangles; points kept as listed (no merging).
//  - STL (ASCII or binary): single-precision coordinates; solids with the
//    same name share a region; faces in file order; vertex occurrences
//    merged within 1e-13 (the merged point keeps its last occurrence).
// Unsupported content is refused (io::refuse) in the name of `tool`.
#pragma once

#include <array>
#include <string>
#include <vector>

namespace vela::utilities {

struct TriSurfaceData {
    std::vector<std::array<double, 3>> points;
    std::vector<std::array<int, 3>> faces;
    std::vector<int> region;
    std::vector<std::string> regionNames;  // empty name: not known
};

TriSurfaceData readObjSurface(const std::string& text, const std::string& file, const char* tool);
TriSurfaceData readStlSurface(const std::string& raw, const std::string& file, const char* tool);

}  // namespace vela::utilities
