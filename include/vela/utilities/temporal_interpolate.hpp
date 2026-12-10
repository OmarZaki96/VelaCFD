// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela temporalInterpolate`: OpenFOAM's temporalInterpolate utility.
// Writes vol and surface fields at evenly spaced times between the selected
// time directories, interpolated linearly or with a cubic spline.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "temporalInterpolate". Returns the process exit code.
int runTemporalInterpolate(const std::vector<std::string>& args);

}  // namespace vela::utilities
