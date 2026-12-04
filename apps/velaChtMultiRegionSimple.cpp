// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Steady multi-region conjugate heat transfer (chtMultiRegionSimpleFoam cases).
#include "solver_main.hpp"
#include "vela/solvers/cht_multi_region.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::ChtMultiRegionSimpleSolver>(
        argc, argv, "velaChtMultiRegionSimple",
        "Steady multi-region conjugate heat transfer; reads chtMultiRegionSimpleFoam cases (solid regions).");
}
