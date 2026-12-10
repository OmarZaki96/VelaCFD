// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela writeMeshObj`: the mesh as OBJ files for debugging, as OpenFOAM
// v1912's writeMeshObj writes them.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "writeMeshObj". Returns the process exit code.
int runWriteMeshObj(const std::vector<std::string>& args);

}  // namespace vela::utilities
