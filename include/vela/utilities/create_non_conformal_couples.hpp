// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createNonConformalCouples`: OpenFOAM 13's createNonConformalCouples.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createNonConformalCouples". Returns the process exit code.
int runCreateNonConformalCouples(const std::vector<std::string>& args);

// OpenFOAM 13's fvMeshStitcher log when a utility loads a mesh with
// non-conformal cyclic couples (the couples' intersections and the
// stitched cells' openness and projected volume fraction); empty for a
// mesh without non-conformal patches. Couples it does not reproduce are
// refused under `tool`'s name.
std::string nonConformalStitchLog13(const std::string& caseDir, const std::string& regionPath,
                                    const std::string& timeName, int precision, const std::string& tool);

}  // namespace vela::utilities
