// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Steady incompressible solver, SIMPLE/SIMPLEC (simpleFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/incompressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::SimpleSolver>(
        argc, argv, "velaSimple",
        "Steady-state solver for incompressible flow (SIMPLE/SIMPLEC); reads simpleFoam cases.");
}
