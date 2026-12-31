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
#include <iosfwd>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"

namespace vela::utilities {

struct TriSurfaceData {
    std::vector<std::array<double, 3>> points;
    std::vector<std::array<int, 3>> faces;
    std::vector<int> region;
    std::vector<std::string> regionNames;  // empty name: not known
};

// The raw STL triangles (9 single-precision coordinates each), their solid
// (region) and the solid names ("" when unnamed or binary). Binary facet
// attributes are refused, or with attributeZones each distinct attribute is
// a region (numbered by first appearance) as MeshedSurface reads them.
struct StlTriangles {
    std::vector<std::array<float, 9>> tris;
    std::vector<int> region;
    std::vector<std::string> names;
    bool ascii = false;
};
StlTriangles readStlTriangles(const std::string& raw, const std::string& file, const char* tool,
                              bool attributeZones = false);

// `longDouble`: coordinates read as long double then rounded to double
// (v1912); otherwise read straight to double (OpenFOAM 13). `sortByRegion`:
// faces stably sorted by region (v1912); otherwise in file order.
TriSurfaceData readObjSurface(const std::string& text, const std::string& file, const char* tool,
                              bool longDouble = true, bool sortByRegion = true);
// foamNumbering: points numbered as Foam::mergePoints numbers them (by
// distance from the origin), as triSurface's STL reader does; otherwise by
// first occurrence.
TriSurfaceData readStlSurface(const std::string& raw, const std::string& file, const char* tool,
                              bool foamNumbering = false);

// Read an OBJ or STL file as triSurface does, naming unnamed regions as it
// does (zone<i> for OBJ, "solid" for ASCII STL; binary STL stays unnamed,
// written as patch<i>).
TriSurfaceData readTriSurface(const std::string& path, const char* tool);

// The extension of a surface file name ("obj", "stl", ...).
std::string surfaceExt(const std::string& path);

// Write as triSurface::write does (OBJ and VTK grouped by region; STL in
// face order with a solid per run of one region, or with sortStl one solid
// per region; binary STL with the region as attribute), numbers at
// `precision` significant digits (VTK points as floats, `vtkPerLine`
// numbers a line: 6 in v1912, 9 in v2412).
void writeTriSurface(const TriSurfaceData& s, const std::string& path, bool sortStl, int precision, int vtkPerLine = 6);

// triSurface::writeStats: triangles and regions used, used vertices and
// their bounding box.
void writeTriSurfaceStats(const TriSurfaceData& s, std::ostream& os);

// The patch names of a surface as triSurface sets them (patch<i> when
// unnamed), one per region up to the highest used.
std::vector<std::string> patchNames(const TriSurfaceData& s);

// triSurfaceSearch::calcInside of a closed surface (defined with the
// snappyHexMesh surface search): outside the octree's bounding box is
// outside, else the side of the nearest triangle. Open surfaces are refused.
std::vector<char> triSurfaceCalcInside(const TriSurfaceData& d, const std::vector<Vec3>& samples, const char* tool);

// OpenFOAM 13/14 surfaceFeatures closeness { pointCloseness yes; }: for
// each surface point (local numbering, first use in the faces) the nearest
// distance to the surface across its inside and its outside, from rays
// along each of its faces' normals (with the snappyHexMesh surface search).
// Points with no hit get 1/eps. Angle tolerances in degrees.
void triSurfacePointCloseness(const TriSurfaceData& d, double internalTolDeg, double externalTolDeg,
                              std::vector<double>& internal, std::vector<double>& external, const char* tool);

}  // namespace vela::utilities
