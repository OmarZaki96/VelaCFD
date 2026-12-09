// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRblockMesh`: OpenFOAM's PDRblockMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "PDRblockMesh". Returns the process exit code.
int runPDRblockMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
