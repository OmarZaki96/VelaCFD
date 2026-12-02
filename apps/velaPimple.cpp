// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient incompressible solver, PISO/PIMPLE (pimpleFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/incompressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::PimpleSolver>(
        argc, argv, "velaPimple",
        "Transient solver for incompressible flow (PISO/PIMPLE); reads pimpleFoam and pisoFoam cases.");
}
