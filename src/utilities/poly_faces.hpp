// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's constant/fvMesh/polyFaces: the poly faces behind the finite
// volume faces of the non-conformal patches (createNonConformalCouples,
// decomposePar).
#pragma once

#include <map>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

struct PolyFacesPatch {
    std::string name;
    std::string type;                           // the patch's type
    const std::vector<label>* faces = nullptr;  // non-conformal patches: their poly faces
    // A processor's nonConformalMappedWall patch: where each neighbour
    // processor's block starts (procOffsets); null or empty for none.
    const std::vector<label>* procOffsets = nullptr;
};

// The file's text, patches in boundary order.
std::string polyFacesText(const std::vector<PolyFacesPatch>& patches, const std::string& location,
                          const io::WriteOptions& opts);

// The poly faces of every non-conformal patch of a polyFaces file, by patch
// name.
std::map<std::string, std::vector<label>> readNonConformalPolyFaces(const std::string& path);

// The procOffsets of every processor nonConformalMappedPolyFaces patch of a
// polyFaces file (List<label> N(...) or N{v}), by patch name.
std::map<std::string, std::vector<label>> readMappedProcOffsets(const std::string& path);

}  // namespace vela::utilities
