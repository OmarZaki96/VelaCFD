// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient multi-region conjugate heat transfer (chtMultiRegionFoam cases).
#include "solver_main.hpp"
#include "vela/solvers/cht_multi_region.hpp"

int main(int argc, char** argv) {
    return vela::apps::solverMain<vela::solvers::ChtMultiRegionPimpleSolver>(
        argc, argv, "velaChtMultiRegion",
        "Transient multi-region conjugate heat transfer; reads chtMultiRegionFoam cases (solid regions).");
}
