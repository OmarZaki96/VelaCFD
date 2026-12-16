// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela removeFaces`: OpenFOAM v1912's removeFaces (see
// src/utilities/remove_faces.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "removeFaces". Returns the process exit code.
int runRemoveFaces(const std::vector<std::string>& args);

}  // namespace vela::utilities
