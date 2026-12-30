// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// interpolationCellPointFace sample weights (OpenFOAM v2412 and 13 share
// the algorithm): for a point inside a cell, the tet (two face points, the
// face centre, the cell centre) holding it, with distance-based weights.
// The face value is the linear face interpolate, a boundary face's patch
// value, or the cell value on an empty patch.

#include <memory>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects {

struct CellPointFaceWeights {
    int mode = 0;                  // 0: the tet, 1: a face triangle, 2: the face value only
    label p[2] = {-1, -1};         // the tet's two face points (PolyMesh numbering)
    label face = -1;               // the tet's face (PolyMesh numbering)
    double phi[4] = {0, 0, 0, 0};  // weights of p[0], p[1], the face, the cell (mode 0)
};

class CellPointFaceLocator {
public:
    explicit CellPointFaceLocator(const PolyMesh& mesh);
    ~CellPointFaceLocator();
    CellPointFaceWeights weights(const Vec3& x, label cell) const;
    // Linear face weights of the internal faces (surfaceInterpolation).
    const std::vector<double>& faceWeights() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::functionObjects
