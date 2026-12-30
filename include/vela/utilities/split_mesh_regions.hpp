// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitMeshRegions`: OpenFOAM's splitMeshRegions utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "splitMeshRegions". Returns the process exit code.
int runSplitMeshRegions(const std::vector<std::string>& args);

// For -parallel (merged-case driver): also write each region's cell map to
// <region polyMesh>/.velaCellRegionAddressing in forms (OpenFOAM 14) that
// write no cellRegionAddressing.
void setSplitMeshRegionsPrivateAddressing(bool on);

}  // namespace vela::utilities
