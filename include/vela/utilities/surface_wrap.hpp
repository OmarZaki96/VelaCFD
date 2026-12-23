// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// vela surfaceWrap: a closed, manifold surface around the fluid side of
// messy CAD triangles (holes, gaps, overlaps, sheets), from
// system/surfaceWrapDict (docs/surface-wrapping.md).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

int runSurfaceWrap(const std::vector<std::string>& args);

}  // namespace vela::utilities
