// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <vector>

#include "vela/core/memory.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// The geometry of a moving mesh computed on the backend: the same formulas
// and order of operations as computeGeometry and faceSweptVolumes (shared
// in geometry_kernels.hpp), so the values are the same bit for bit. Cell
// sums gather each cell's faces in the order the host loops add them (the
// faces it owns, then the faces it neighbours, each in increasing order).
// Meshes with cyclicACMI patches (face areas scaled by the overlap) keep
// the host geometry.
class DeviceGeometry {
public:
    explicit DeviceGeometry(const PolyMesh& mesh);

    // Whether it was built for a mesh with this topology.
    bool matches(const PolyMesh& mesh) const;

    // The geometry of the mesh at points p1 and the volumes its faces sweep
    // moving from p0 to p1.
    void compute(const std::vector<Vec3>& p0, const std::vector<Vec3>& p1, bool foundation);

    MeshGeometry toHost() const;
    std::vector<scalar> sweptVolumes() const { return sv_.toHost(); }

private:
    label nP_ = 0, nF_ = 0, nIF_ = 0, nC_ = 0;
    Array<label> faceOff_, faceVerts_, ownOff_, ownFaces_, neiOff_, neiFaces_;
    Array<Vec3> p0_, p1_, Cf_, Sf_, C_;
    Array<scalar> V_, sv_;
};

}  // namespace vela
