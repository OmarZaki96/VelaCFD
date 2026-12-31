// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZones`: OpenFOAM 13's createZones utility (system/
// createZonesDict zone generators -> constant/polyMesh cellZones, faceZones
// and pointZones).
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "vela/core/config.hpp"

namespace vela {
struct PolyMesh;
struct MeshGeometry;
namespace io {
struct MeshExtras;
struct Zone;
class Dictionary;
}  // namespace io
}  // namespace vela

namespace vela::utilities {

// Runs the zone generators of `dict` (createZonesDict or OpenFOAM 13's
// constant/zonesGenerator) on `mesh`, storing their zones in `extras`
// (replacing zones of the same name and kind).
void applyZoneGenerators(const PolyMesh& mesh, io::MeshExtras& extras, const io::Dictionary& dict,
                         const std::string& caseDir, const std::string& dictPath);

// OpenFOAM 13 zone generators with `moveUpdate yes` are generated again
// after every mesh motion. Returns the names of those whose zones on
// `mesh` (the moved mesh) differ from the ones in `extras`.
std::vector<std::string> changedMoveUpdateZones(const PolyMesh& mesh, const io::MeshExtras& extras,
                                                const io::Dictionary& dict, const std::string& caseDir);

// OpenFOAM 13's zoneGenerator::New(name, zoneTypes::face, ...): runs the
// generator `dict` with zoneType face and returns its faces (generator
// order) and its type name.
std::vector<label> generateFaceZone(const PolyMesh& mesh, io::MeshExtras& extras, const io::Dictionary& dict,
                                    const std::string& caseDir, std::string& type);

// zoneGenerator::New(name, mesh, dict), with zoneType `defaultZoneType`
// added when not null: the generated cell and face zones and the type.
struct GeneratedZone {
    bool hasCells = false, hasFaces = false;
    std::vector<label> cells, faces;
    std::string type;
};
// `defaultsName`: when not empty, the "Default: name/moveUpdate" lines
// OpenFOAM 13 prints with InfoSwitches/writeOptionalEntries, naming the
// dictionary so.
GeneratedZone generateZone(const PolyMesh& mesh, io::MeshExtras& extras, const std::string& name,
                           const io::Dictionary& dict, const std::string& caseDir, const char* defaultZoneType,
                           const std::string& defaultsName = "");

// Lets readField evaluate OpenFOAM 14's `internalField { type zonal; ... }`
// (DimensionedFieldFunctions::Zonal): defaultValue everywhere, then each
// zone's value on the cells its zone generator selects, in order. The
// zones are generated on the mesh of the field's case (or region).
void registerZonalInternalField();
// OpenFOAM 14 waveAlpha/waveVelocity internal fields (set_waves.cpp).
std::vector<double> waveFieldFunctionValues(const std::string& caseDir, const std::string& region,
                                            const std::string& timeName, const io::Dictionary& spec, int nComp,
                                            const PolyMesh& mesh);

// OpenFOAM 13 createBaffles' `surface` face selection
// (searchableSurfaceSelection): the internal faces whose owner-to-neighbour
// centre segment hits the surface of `dict` (plate, disk, cylinder or
// triSurface), flipped when the hit normal opposes the segment.
std::vector<std::pair<label, bool>> surfaceLineSelection(const PolyMesh& mesh, const MeshGeometry& geo,
                                                         const io::Dictionary& dict, const std::string& caseDir);

// controlDict InfoSwitches/writeOptionalEntries set.
bool writeOptionalEntries(const std::string& caseDir);

// OpenFOAM 13 generatedZoneSet::read(name, face, ...): the face zone of one
// zone-generator dictionary (zoneType face unless given), with its flips.
io::Zone generateFaceZone(const PolyMesh& mesh, const io::MeshExtras& extras, const io::Dictionary& dict,
                          const std::string& name, const std::string& caseDir);

// Arguments after "createZones". Returns the process exit code.
int runCreateZones(const std::vector<std::string>& args);

}  // namespace vela::utilities
