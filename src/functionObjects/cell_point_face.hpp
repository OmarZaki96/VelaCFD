// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// interpolationCellPointFace weights for one sample point (OpenFOAM v1912,
// v2412 and 13 use the same rule): the tet (cell centre, face centre, two
// points of that face) holding a point inside a cell, or, for a point on a
// face, the triangle (face centre, two face points).
#pragma once

#include <memory>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects {

struct CellPointFaceWeights {
    int mode = 0;  // 0: tet (points, face, cell), 1: face triangle (points, face), 2: the face value only
    label p[2] = {-1, -1};
    label face = -1;  // the face whose value is used (PolyMesh numbering)
    double phi[4] = {0, 0, 0, 0};
};

class CellPointFaceSampler {
public:
    explicit CellPointFaceSampler(const PolyMesh& mesh);
    ~CellPointFaceSampler();
    CellPointFaceSampler(const CellPointFaceSampler&) = delete;
    CellPointFaceSampler& operator=(const CellPointFaceSampler&) = delete;
    // x in cell `cell`; face >= 0 when the sample lies on that face.
    CellPointFaceWeights weights(const Vec3& x, label cell, label face) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::functionObjects
