// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Tetrahedral mesh importers: `vela netgenNeutralToFoam` (Netgen 4.4
// neutral files), `vela tetgenToFoam` (TetGen .node/.ele/.face) and
// `vela mshToFoam` (Adventure .msh, tetrahedra or hexahedra), as OpenFOAM
// v1912 converts them.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the utility name. Return the process exit code.
int runNetgenNeutralToFoam(const std::vector<std::string>& args);
int runTetgenToFoam(const std::vector<std::string>& args);
int runMshToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
