// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineHexMesh`: OpenFOAM's refineHexMesh utility.
#pragma once

#include <string>
#include <vector>

#include "vela/io/writer.hpp"
#include "vela/mesh/hex_refinement.hpp"

namespace vela::utilities {

// The hexRef8 files OpenFOAM writes with a refined mesh (cellLevel,
// pointLevel, refinementHistory, level0Edge) into `outDir`, for a
// one-level refinement of `mesh` (all at level 0) into `refined` by `hex`;
// `cellMids` are the mid points of the refined cells.
void writeHexRefinementData(const PolyMesh& mesh, const PolyMesh& refined, const HexRefinement& hex,
                            const std::vector<label>& cellMids, const std::string& outDir, const std::string& location,
                            const io::WriteOptions& wo, int writePrecision, const char* tool);

// Arguments after "refineHexMesh". Returns the process exit code.
int runRefineHexMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
