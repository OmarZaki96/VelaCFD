// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// One kinematic particle cloud in an incompressible continuous phase, with
// the volume fraction of the parcels and two-way momentum coupling
// (DPMFoam-compatible cases).
#include <cstring>

#include "solver_main.hpp"
#include "vela/solvers/dpm.hpp"

int main(int argc, char** argv) {
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], "-cloud") == 0 || std::strcmp(argv[i], "--cloud") == 0)
            vela::solvers::DPMSolver::cloudName() = argv[i + 1];
    return vela::apps::solverMain<vela::solvers::DPMSolver>(
        argc, argv, "velaDPM",
        "Transient solver for one kinematic particle cloud in an incompressible continuous phase, with the volume "
        "fraction of the parcels and two-way momentum coupling; reads DPMFoam cases (-cloud <name>, default "
        "kinematicCloud).");
}
