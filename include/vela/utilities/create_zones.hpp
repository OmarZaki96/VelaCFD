// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZones`: OpenFOAM 13's createZones utility (system/
// createZonesDict zone generators -> constant/polyMesh cellZones, faceZones
// and pointZones).
#pragma once

#include <string>
#include <vector>

namespace vela {
struct PolyMesh;
namespace io {
struct MeshExtras;
class Dictionary;
}  // namespace io
}  // namespace vela

namespace vela::utilities {

// Runs the zone generators of `dict` (createZonesDict or OpenFOAM 13's
// constant/zonesGenerator) on `mesh`, storing their zones in `extras`
// (replacing zones of the same name and kind).
void applyZoneGenerators(const PolyMesh& mesh, io::MeshExtras& extras, const io::Dictionary& dict,
                         const std::string& caseDir, const std::string& dictPath);

// Arguments after "createZones". Returns the process exit code.
int runCreateZones(const std::vector<std::string>& args);

}  // namespace vela::utilities
