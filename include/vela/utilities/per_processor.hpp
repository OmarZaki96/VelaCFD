// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `-parallel` for utilities that work on each processor mesh on its own
// (topoSet with local sources, checkMesh, patchSummary): every process of
// an MPI launch runs the serial utility on its processor directory.
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities {

// The rank of this process when an MPI launcher started it (mpirun, srun,
// ...), read from the launcher's environment; 0 otherwise.
int launcherRank();

// The number of processes of the MPI launch (1 without one).
int launcherSize();

// Runs `run` (the serial utility) with `args` minus -parallel on
// processor<rank> of the case: a scratch case whose system and constant
// entries are the case's, with the processor's mesh and time directories
// (links, so whatever the utility writes there lands in the processor
// directory; new time directories are moved back). Only rank 0 prints.
int runPerProcessor(const std::string& tool, const std::vector<std::string>& args,
                    const std::function<int(const std::vector<std::string>&)>& run);

// OpenFOAM's name of the case's run time: the case directory's name, and in
// a runPerProcessor run the case's name followed by processor<rank>.
std::string perProcessorCaseName(const std::string& caseDir);

// Copies the undecomposed mesh directory `rootMesh` to `to`: the mesh, its
// zones and those other files (pointLevel, cellLevel, sets, ...) that the
// processor mesh directory `procMesh` has too.
void copyRootMesh(const std::string& rootMesh, const std::string& procMesh, const std::string& to);
// Copies fromMesh/level0Edge into toMesh when toMesh has none (one value
// for the whole mesh, kept by each processor of OpenFOAM's decomposed runs).
void carryLevel0Edge(const std::string& fromMesh, const std::string& toMesh);

// What a utility run by runOnMergedCase tells it about the meshes it
// writes.
struct MergedCaseHooks {
    // For a mesh the utility wrote (its polyMesh directory), each cell's
    // cell in the mesh it read (nCellsIn cells), or -1 for a new cell with
    // no parent. Unset: the mesh keeps the cells it read, in their order.
    std::function<std::vector<label>(const std::string& meshDir, label nCellsIn)> parentCells;
    // Decomposed fields are left as they are (a utility that reads no
    // fields, as OpenFOAM's refineMesh); otherwise they are refused.
    bool keepDecomposedFields = false;
};

// `-parallel` for utilities that change the mesh across processors
// (createBaffles, splitBaffles, splitMeshRegions, ...): rank 0 merges the
// processor meshes of the case (or takes the undecomposed mesh when the
// processors are its decomposition), runs `run` (the serial utility) with
// `args` minus -parallel on that merged mesh, and decomposes each mesh it
// writes again with every cell on its parent cell's processor, in the
// parent cells' order. The undecomposed case gets the serial mesh too. The
// other ranks return at once.
int runOnMergedCase(const std::string& tool, const std::vector<std::string>& args,
                    const std::function<int(const std::vector<std::string>&)>& run, const MergedCaseHooks& hooks = {});

}  // namespace vela::utilities
