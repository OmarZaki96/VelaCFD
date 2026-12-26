// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// v2412's cellDecomposer function object for `vela postProcess -func` on a
// case without time directories (OpenFOAM falls back to 'constant').
#pragma once
#include <string>
#include <vector>

namespace vela::utilities {
// Whether every function is a system/<name> dictionary of type cellDecomposer.
bool isCellDecomposerOnly(const std::string& caseDir, const std::vector<std::string>& funcNames);
// Runs them after postProcess's "Create time" line; returns the exit code.
int runCellDecomposer(const std::string& caseDir, const std::vector<std::string>& funcNames);
}  // namespace vela::utilities
