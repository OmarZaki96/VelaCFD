// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Passive transport of one kinematic particle cloud in a given velocity
// field (icoUncoupledKinematicParcelFoam-compatible cases).
#include <cstring>

#include "solver_main.hpp"
#include "vela/solvers/lagrangian.hpp"

int main(int argc, char** argv) {
    for (int i = 1; i + 1 < argc; ++i)
        if (std::strcmp(argv[i], "-cloud") == 0 || std::strcmp(argv[i], "--cloud") == 0)
            vela::solvers::IcoUncoupledKinematicParcelSolver::cloudName() = argv[i + 1];
    return vela::apps::solverMain<vela::solvers::IcoUncoupledKinematicParcelSolver>(
        argc, argv, "velaIcoUncoupledKinematicParcel",
        "Transient solver for the passive transport of a single kinematic particle cloud in a given velocity "
        "field; reads icoUncoupledKinematicParcelFoam cases (-cloud <name>, default kinematicCloud).");
}
