// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela vtkUnstructuredToFoam`: a legacy ASCII VTK unstructured grid to
// polyMesh, as OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "vtkUnstructuredToFoam". Returns the process exit code.
int runVtkUnstructuredToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
