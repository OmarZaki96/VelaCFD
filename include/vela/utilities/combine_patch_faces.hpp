// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela combinePatchFaces`: OpenFOAM's combinePatchFaces (merge coplanar
// boundary faces of a cell, remove in-line points).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "combinePatchFaces". Returns the process exit code.
int runCombinePatchFaces(const std::vector<std::string>& args);

}  // namespace vela::utilities
