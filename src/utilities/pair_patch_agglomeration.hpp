// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// OpenFOAM v1912 pairPatchAgglomeration (internal header; implemented in
// face_agglomerate.cpp): pairwise agglomeration of a patch's faces level by
// level (at most 50 levels) until it has at most nCoarsest faces or a level
// no longer shrinks. Returns the coarsest face of every face
// (restrictTopBottomAddressing). faces: in labels of pts (local points).

#include <string>
#include <vector>

#include "primitive_patch.hpp"

namespace vela::utilities {

std::vector<label> agglomeratePatch(const std::vector<std::vector<label>>& faces0, const std::vector<PPoint>& pts,
                                    label nCoarsest, double featureAngle, label mergeLevels,
                                    const std::string& patchName);

}  // namespace vela::utilities
