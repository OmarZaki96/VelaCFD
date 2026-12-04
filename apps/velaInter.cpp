// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two-phase VOF solver (interFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/inter.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::InterSolver>(
        argc, argv, "velaInter",
        "Transient solver for two incompressible, isothermal, immiscible fluids with a VOF interface (MULES); "
        "reads interFoam cases.");
}
