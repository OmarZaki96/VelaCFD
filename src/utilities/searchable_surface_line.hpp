// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The searchable surfaces of the OpenFOAM 13 mesh utilities (plate, disk,
// cylinder, triSurface; read from a dictionary's `surface` entry), as a
// segment query: the surface normal at the segment's nearest hit, or
// nothing.

#include <functional>
#include <optional>
#include <string>

#include "vela/core/vector.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::utilities {

using SurfaceLine = std::function<std::optional<Vec3>(const Vec3& start, const Vec3& end)>;

// d: the selection dictionary (surface <type>; and the type's entries).
SurfaceLine searchableSurfaceLine(const io::Dictionary& d, const std::string& caseDir);

}  // namespace vela::utilities
