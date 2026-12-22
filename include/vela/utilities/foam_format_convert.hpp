// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamFormatConvert`: OpenFOAM's foamFormatConvert utility. Rewrites
// the mesh and field files of a case in the controlDict writeFormat,
// writePrecision and writeCompression.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamFormatConvert". Returns the process exit code.
int runFoamFormatConvert(const std::vector<std::string>& args);

}  // namespace vela::utilities
