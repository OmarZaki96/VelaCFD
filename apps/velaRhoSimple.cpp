// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Steady compressible solver, SIMPLE/SIMPLEC (rhoSimpleFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/compressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::RhoSimpleSolver>(
        argc, argv, "velaRhoSimple",
        "Steady-state solver for compressible flow (SIMPLE/SIMPLEC); reads rhoSimpleFoam cases.");
}
