// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The overset cellVolumeWeight overlaps of many (src, tgt) cell pairs in
// one backend pass (device kernels in CUDA builds), with the same kernels
// (overset_overlap_kernels.hpp) as the host walk: compiled without fused
// multiply-adds, the volumes equal the host's bit for bit.
#pragma once

#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::overset {

// One sub-mesh's cell arrays, as kernels::CellsView reads them (host
// vectors; copied to the backend for the pass).
struct OverlapMeshHost {
    const std::vector<label>* cellFaceOffsets;
    const std::vector<label>* cellFaces;
    const std::vector<label>* faceOffsets;
    const std::vector<label>* faceVertices;
    const std::vector<label>* owner;
    const std::vector<Vec3>* points;
    const std::vector<Vec3>* cellCentres;
};

// vol[k], maxPartial[k]: the full overlap of src cell pairSrc[k] with tgt
// cell pairTgt[k] (no threshold). Throws if a clipping list overflows.
void backendCellOverlaps(const OverlapMeshHost& src, const OverlapMeshHost& tgt, const std::vector<label>& pairSrc,
                         const std::vector<label>& pairTgt, std::vector<scalar>& vol, std::vector<scalar>& maxPartial);

}  // namespace vela::overset
