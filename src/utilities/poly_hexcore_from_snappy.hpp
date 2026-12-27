// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <string>

namespace vela::utilities {

// The polyHexcoreMeshDict text equivalent to the case's
// system/snappyHexMeshDict (OpenFOAM v1912, v2412 or 13), using the
// blockMesh background in constant/polyMesh for the domain. Settings with
// no polyHexcoreMesh counterpart are recorded as notices (io::notices()).
std::string polyHexcoreDictFromSnappy(const std::string& caseDir);

}  // namespace vela::utilities
