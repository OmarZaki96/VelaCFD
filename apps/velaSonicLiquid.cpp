// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient solver for a compressible liquid with constant compressibility
// (sonicLiquidFoam-compatible cases).
#include "solver_main.hpp"
#include "vela/solvers/sonic_liquid.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::SonicLiquidSolver>(
        argc, argv, "velaSonicLiquid",
        "Transient solver for trans-sonic/supersonic, laminar flow of a compressible liquid; reads sonicLiquidFoam "
        "cases.");
}
