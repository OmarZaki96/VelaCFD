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

}  // namespace vela::utilities
