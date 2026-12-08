// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient isentropic solver for low Mach number aeroacoustics
// (rhoPimpleAdiabaticFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/compressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::RhoPimpleAdiabaticSolver>(
        argc, argv, "velaRhoPimpleAdiabatic",
        "Transient solver for weakly compressible, isentropic flow (low Mach number aeroacoustics); reads "
        "rhoPimpleAdiabaticFoam cases.");
}
