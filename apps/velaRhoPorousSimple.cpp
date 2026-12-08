// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Steady compressible solver with porosity zones (rhoPorousSimpleFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/compressible.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::RhoPorousSimpleSolver>(
        argc, argv, "velaRhoPorousSimple",
        "Steady solver for compressible turbulent flow with implicit or explicit porosity; reads rhoPorousSimpleFoam "
        "cases.");
}
