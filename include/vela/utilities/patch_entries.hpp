// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Boundary-file entries of patches created by the mesh utilities
// (createPatch, blockMesh), written the way OpenFOAM v1912's patch classes
// write them: the patch type's group added to inGroups, the cyclic/AMI and
// mapped defaults filled in, entries a known type does not use dropped,
// and every entry kept for types the utilities do not load (overset, ...).
#pragma once

#include <string>

#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// The entry for patch `name` from its dictionary (patchInfo, or a blockMesh
// boundary entry; `faces` is ignored). `utility` names the caller in
// refusals. `overset`: the case loads the overset library (controlDict
// libs), which makes overset a constraint type instead of a generic one.
// `meshName`: the region the patch is in (OpenFOAM 13 mapped patches).
io::PatchInfo patchEntry(const std::string& name, const io::Dictionary& info, const char* utility,
                         bool overset = false, const std::string& meshName = "region0");

// Whether controlDict's libs load the overset library.
bool oversetLoaded(const io::Dictionary& controlDict);

// Orders the neighbour half (the higher patch index) of every cyclic pair
// with a `touched` half to match its owner half face by face, as
// OpenFOAM's topology change does: faces[p] holds the mesh faces of patch
// p in their new order; rotateBy[f] is set to the vertex that becomes the
// first one of face f (the image of the owner face's first vertex). Uses
// the pair's transform (translational, rotational, or worked out from the
// patch geometry); throws if the halves do not match within matchTolerance.
void orderCyclicHalves(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<Patch>& patches,
                       const std::vector<io::PatchInfo>& infos, std::vector<std::vector<label>>& faces,
                       std::vector<label>& rotateBy, const std::vector<char>& touched);

// True for cyclic patch types whose halves are ordered face by face.
bool isOrderedCyclicType(const std::string& type);
}  // namespace vela::utilities
