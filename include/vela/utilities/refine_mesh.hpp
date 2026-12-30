// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineMesh`: OpenFOAM's refineMesh utility (directional cell
// splitting).
#pragma once

#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities {

// Arguments after "refineMesh". Returns the process exit code.
int runRefineMesh(const std::vector<std::string>& args);

// Asks the next OpenFOAM 13/14 refineMesh run to write, to `path`, the cell
// of the mesh it read that each cell of the mesh it wrote comes from, as a
// label list (refineMesh -parallel keeps each cell on its parent's
// processor). An empty path turns it off.
void setRefineMeshParentCellsFile(const std::string& path);
// refineMesh -parallel on the merged mesh: each cell's processor and the
// case the processors are in, for the counts and paths the log shows as
// OpenFOAM's decomposed refineMesh does. Empty: a serial run.
void setRefineMeshParallelLog(const std::vector<label>& cellProc, const std::string& rootCase);
// refineMesh -parallel: keeps a copy of the processor meshes of `root`
// before the merged run (the serial arguments from `args`), so that
// refineMeshExactProcessorMeshes can refine each on its own, as OpenFOAM's
// decomposed refineMesh does, for its face and point numbering. Returns
// the refined polyMesh directories, one per processor, when every
// processor face is refined alike on both sides; else none (the merged
// run's redecomposed meshes stay).
void stashRefineMeshProcessorMeshes(const std::string& root, const std::vector<std::string>& args);
std::vector<std::string> refineMeshExactProcessorMeshes(const std::string& root, const std::string& rel);
void clearRefineMeshProcessorStash();

}  // namespace vela::utilities
