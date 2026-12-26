// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToVTK`: OpenFOAM's foamToVTK utility.
#pragma once

#include <string>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// Arguments after "foamToVTK". Returns the process exit code.
int runFoamToVTK(const std::vector<std::string>& args);

// OpenFOAM v2412 decomposePar -dry-run -cellDist: the mesh as a binary
// .vtu with cell data procID (the processor of each cell) and cellID.
void writeCellDistVtu(const std::string& file, const std::string& caseName, const PolyMesh& mesh,
                      const std::vector<label>& cellProc);

}  // namespace vela::utilities
