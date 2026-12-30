// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The log OpenFOAM's AMI constructor prints when a cyclicAMI couple's
// weights are first computed (checkMesh -allGeometry, and in v2412 any
// utility whose fields evaluate their coupled patches, e.g. setFields).
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// Log the creation of the AMI between owner patch `i` and neighbour patch
// `j` (v2412 form when `esi24`, else v1912): face counts, the requireMatch
// bounding-box warning (v2412; v1912 refuses for `utility`) and the weight
// sums. Fills the per-face weight sums of each side when asked.
void logAmiCreation(const PolyMesh& mesh, const MeshGeometry& geo, std::size_t i, std::size_t j, bool esi24,
                    const std::string& utility, std::vector<double>* src = nullptr, std::vector<double>* tgt = nullptr);

// Every cyclicAMI couple of the mesh (owner side first), as v2412 creates
// them on the first evaluation of a field's coupled patches. cyclicPeriodicAMI
// couples (and cyclicAMI ones with a periodic patch) are refused for
// `utility`. With `acmiOnly`, only the cyclicACMI couples (v2412 builds
// their AMI when the polyMesh is constructed, e.g. in blockMesh).
void logAllAmiCreation(const PolyMesh& mesh, const MeshGeometry& geo, const std::string& utility,
                       bool acmiOnly = false);

// The coupling entries of every patch (neighbourPatch, lowWeightCorrection,
// requireMatch, nonOverlapPatch, periodicPatch, transform and its vectors)
// from its boundary dictionary, `dicts` in the order of mesh.patches.
void readPatchCouplings(PolyMesh& mesh, const std::vector<const io::Dictionary*>& dicts);

}  // namespace vela::utilities
