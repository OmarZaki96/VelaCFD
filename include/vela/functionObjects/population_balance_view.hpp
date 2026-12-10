// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// What the sizeDistribution function object reads of a population balance
// (the reacting Euler solvers' populationBalanceModel).

#include <vector>

#include "vela/fv/vol_field.hpp"

namespace vela::functionObjects {

struct PopulationBalanceView {
    struct SizeGroup {
        const fv::volScalarField* f = nullptr;      // the size-group fraction
        const fv::volScalarField* alpha = nullptr;  // its velocity group's phase
        double x = 0, d = 0;                        // representative volume and diameter
        double formFactor = 0;                      // its velocity group's
    };
    std::vector<SizeGroup> groups;
    // Class boundaries v_0..v_N: x_0, the midpoints, x_{N-1}.
    std::vector<double> v;
};

}  // namespace vela::functionObjects
