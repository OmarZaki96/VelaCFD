// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRblockMesh`: OpenFOAM's PDRblockMesh utility.
#pragma once

#include <array>
#include <string>
#include <vector>

namespace vela::io {
class Dictionary;
}

namespace vela::utilities {

// Grid points of the x, y and z directions of a PDRblockMeshDict (control
// points times `scale`, nCells, ratios), read silently as OpenFOAM's
// PDRblock::read does for PDRsetFields. `precision` formats error messages.
std::array<std::vector<double>, 3> readPDRblockGrid(const io::Dictionary& dict, int precision);

// v2412 PDRblock::read's report of the outer region ("No outer region" or
// its type, onGround, sizes and nCells).
std::string pdrOuterReport(const io::Dictionary& dict, int precision);

// Arguments after "PDRblockMesh". Returns the process exit code.
int runPDRblockMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
