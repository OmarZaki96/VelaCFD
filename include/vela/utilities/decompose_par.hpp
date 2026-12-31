// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela decomposePar` and `vela reconstructPar`: OpenFOAM's utilities that
// split a case into processor directories and join them back.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the utility name. Return the process exit code.
int runDecomposePar(const std::vector<std::string>& args);
int runReconstructPar(const std::vector<std::string>& args);

// OpenFOAM v2412 -allRegions: the regions of constant/regionProperties
// (region types in sorted order, each type's regions as listed); `tool`
// names the utility in a refusal.
std::vector<std::string> regionPropertiesNames(const std::string& caseDir, const std::string& tool);

}  // namespace vela::utilities
