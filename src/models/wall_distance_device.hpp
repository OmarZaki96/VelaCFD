// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// meshWave on the device for meshes without coupled patches: the ordered
// wave (vela/mesh/ordered_wave.hpp) with the host wave's wall point, so the
// result is the host wave's bit for bit.
#include <vector>

#include "vela/mesh/poly_mesh.hpp"
#include "wall_point.hpp"

namespace vela::models::detail {

// Each cell's faces in OpenFOAM primitiveMesh::cells() order (the faces
// it owns, then those it neighbours, each ascending). version changes when
// the topology does.
struct CellFaces {
    std::vector<label> owner, neighbour;  // the topology they were built for
    label nCells = -1;
    std::vector<label> offsets, faces;
    long long version = 0;
};
// Kept per thread between calls: rebuilt only when the mesh's owner or
// neighbour lists change.
const CellFaces& cellFacesOf(const PolyMesh& mesh);

// Whether meshWave runs on the device: the GPU backend unless
// VELA_WAVE_HOST=1; on the CPU backend only with VELA_WAVE_DEVICE=1 (the
// same result; the sequential host loop is faster on few threads).
bool deviceWaveEnabled();

struct DeviceWaveResult {
    std::vector<scalar> cellDistSqr, faceDistSqr, cellData, faceData;
    std::vector<Vec3> cellNormal, faceNormal;
};

// seedInfo: the values of the seed faces, in list order. C and Cf: cell
// and face centres. Normals and data of every cell and face only when
// asked for. devC and devCf: the same centres already on the backend
// (skips their upload), or null.
void deviceMeshWave(const PolyMesh& mesh, const CellFaces& cellFaces, const std::vector<Vec3>& C,
                    const std::vector<Vec3>& Cf, const Vec3* devC, const Vec3* devCf,
                    const std::vector<WallPoint>& seedInfo, const std::vector<label>& seeds, scalar yPlusCutOff,
                    const Vec3* direction, label maxIter, bool normals, bool data, DeviceWaveResult& out);

}  // namespace vela::models::detail
