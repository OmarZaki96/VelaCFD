// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's thermophysical utilities: adiabaticFlameT,
// mixtureAdiabaticFlameT, equilibriumFlameT and equilibriumCO.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the utility name. Return the process exit code.
int runAdiabaticFlameT(const std::vector<std::string>& args);
int runMixtureAdiabaticFlameT(const std::vector<std::string>& args);
int runEquilibriumFlameT(const std::vector<std::string>& args);
int runEquilibriumCO(const std::vector<std::string>& args);

}  // namespace vela::utilities
