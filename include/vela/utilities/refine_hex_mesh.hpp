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

// OpenFOAM's refinementHistory: per entry its parent (-1 none) and its 8
// children (empty: not split), per cell its visible entry (-1 none).
struct HexRefinementHistory {
    std::vector<label> parent;
    std::vector<std::vector<label>> children;
    std::vector<label> visible;
    // Records a hexRef8 refinement of `refinedCells` of `oldMesh` (levels
    // as before it) into `refined`; `cellMids` are the cells' mid points in
    // ascending cell order, `reverseCellMap` the old -> new cell map.
    void addRefinement(const PolyMesh& oldMesh, const std::vector<label>& oldCellLevel,
                       const std::vector<label>& oldPointLevel, const PolyMesh& refined,
                       const std::vector<label>& refinedCells, const std::vector<label>& cellMids,
                       const std::vector<label>& reverseCellMap);
    // OpenFOAM's compacted numbering (as it is written).
    void compact();
};

// The same files for a refinement with history `history` (written compacted).
void writeHexRefinementData(const PolyMesh& refined, const std::vector<label>& cellLevel,
                            const std::vector<label>& pointLevel, scalar level0Edge, HexRefinementHistory history,
                            const std::string& outDir, const std::string& location, const io::WriteOptions& wo,
                            int writePrecision, const char* tool);

// Arguments after "refineHexMesh". Returns the process exit code.
int runRefineHexMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
