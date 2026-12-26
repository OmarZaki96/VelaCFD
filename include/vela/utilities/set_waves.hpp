// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setWaves`: OpenFOAM 13's setWaves utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "setWaves". Returns the process exit code.
int runSetWaves(const std::vector<std::string>& args);

// OpenFOAM 14's waveAlpha and waveVelocity field functions: the internal
// values (nComp per cell) of a field of the case at time `time` (region ""
// or a region name), from constant/[<region>/]waveProperties and g, as
// setWaves sets them. Returns false for any other type.
bool evaluateWaveFieldFunction(const std::string& caseDir, const std::string& region, double time,
                               const std::string& type, const std::string& liquidSwitch, int nComp,
                               std::vector<double>& values);

}  // namespace vela::utilities
