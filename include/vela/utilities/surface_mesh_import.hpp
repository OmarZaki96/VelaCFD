// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceMeshImport` / `vela surfaceMeshExport`: OpenFOAM's surfMesh
// import (OBJ/STL to <time>/surfaces/<name>/surfMesh) and export utilities.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the utility name. Return the process exit code.
int runSurfaceMeshImport(const std::vector<std::string>& args);
int runSurfaceMeshExport(const std::vector<std::string>& args);

}  // namespace vela::utilities
