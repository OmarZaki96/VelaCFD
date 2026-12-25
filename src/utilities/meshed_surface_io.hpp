// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Polygon surfaces read and written as OpenFOAM v1912's MeshedSurface does
// (not triSurface: see tri_surface_io.hpp):
//  - OBJ input: "v" read with strtod, "g" starts a zone (faces before any
//    group go to zone0), "f" keeps polygons of 3 or more vertices (the
//    index before '/', minus one), other records are skipped; zones that
//    reappear out of order are gathered by a stable sort; empty zones stay;
//  - STL input (also .gz): vertex occurrences merged, solids are zones
//    ("solid" when unnamed; binary files: one zone per facet attribute,
//    zone<i>), faces stably sorted by zone;
//  - OBJ output: a commented header (points, faces, zones), "v" lines at 6
//    significant digits, then per zone "g <name>" and its "f" lines.
// Unsupported content is refused (io::refuse) in the name of `tool`.
#pragma once

#include <array>
#include <string>
#include <vector>

namespace vela::utilities::msurf {

struct MeshedSurface {
    std::vector<std::array<double, 3>> points;
    std::vector<std::vector<int>> faces;
    std::vector<int> zone;
    std::vector<std::string> zoneNames;
};

// Extension of a surface file name, a trailing .gz ignored.
std::string extOf(std::string name);
// Name without directory and extension (OpenFOAM's fileName::nameLessExt).
std::string stemOf(const std::string& path);
MeshedSurface readMeshedObj(const std::string& text, const std::string& file, const char* tool);
MeshedSurface readMeshedStl(const std::string& raw, const std::string& file, const char* tool);
// Legacy VTK polydata as v1912's VTKsurfaceFormat reads it
// (vtkUnstructuredReader): ASCII only; POINTS (float or double, read as
// strtold numbers), POLYGONS, TRIANGLE_STRIPS (split as OpenFOAM does),
// LINES (ignored); POINT_DATA/CELL_DATA arrays are skipped. All faces go to
// one zone "zone0" (region fields are not read: refused).
// readRegions: a CELL_DATA field named region (or STLSolidLabeling) gives
// the polygons' zones (unnamed); otherwise such a field is refused.
MeshedSurface readMeshedVtk(const std::string& text, const std::string& file, const char* tool,
                            bool readRegions = false);
// precision: IOstream::defaultPrecision (Time sets it to writePrecision).
void writeMeshedObj(const std::string& path, const MeshedSurface& s, int precision = 6);
// STLsurfaceFormat::writeAscii: "solid <zone>" per zone (empty ones too),
// polygons fanned about their first point, all with the normal of their
// first three points.
void writeMeshedStlAscii(const std::string& path, const MeshedSurface& s, int precision = 6);

}  // namespace vela::utilities::msurf
