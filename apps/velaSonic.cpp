// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient trans-sonic/supersonic compressible solver (sonicFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/compressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::SonicSolver>(
        argc, argv, "velaSonic", "Transient solver for trans-sonic/supersonic compressible gas flow; reads sonicFoam cases.");
}
