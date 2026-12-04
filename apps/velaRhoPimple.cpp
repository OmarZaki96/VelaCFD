// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient compressible solver, PIMPLE (rhoPimpleFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/compressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::RhoPimpleSolver>(
        argc, argv, "velaRhoPimple", "Transient solver for compressible flow (PIMPLE); reads rhoPimpleFoam cases.");
}
