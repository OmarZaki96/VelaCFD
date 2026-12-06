// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Density-based compressible solver (rhoCentralFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/rho_central.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::RhoCentralSolver>(
        argc, argv, "velaRhoCentral",
        "Density-based solver for compressible flow (central schemes); reads rhoCentralFoam cases.");
}
