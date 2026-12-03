// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/fv_mesh.hpp"

#include <algorithm>

namespace vela {

FvMesh::FvMesh(const PolyMesh& mesh)
    : nCells_(mesh.nCells),
      nFaces_(mesh.nFaces()),
      nInternalFaces_(mesh.nInternalFaces()),
      patches_(mesh.patches),
      geometry_(computeGeometry(mesh)) {
    mesh.validate();
    const MeshGeometry& g = geometry_;

    std::vector<scalar> magSf(nFaces_), w(nFaces_), dc(nFaces_), ndc(nFaces_);
    for (label f = 0; f < nFaces_; ++f) {
        magSf[f] = mag(g.faceAreas[f]);
        const Vec3 nf = g.faceAreas[f] / std::max(magSf[f], scalar(1e-300));
        const Vec3& Co = g.cellCentres[mesh.owner[f]];
        Vec3 d;
        if (f < nInternalFaces_) {
            const Vec3& Cn = g.cellCentres[mesh.neighbour[f]];
            // OpenFOAM surfaceInterpolation::makeWeights
            const scalar dOwn = std::abs(dot(g.faceAreas[f], g.faceCentres[f] - Co));
            const scalar dNei = std::abs(dot(g.faceAreas[f], Cn - g.faceCentres[f]));
            w[f] = (dOwn + dNei > 0) ? dNei / (dOwn + dNei) : scalar(0.5);
            d = Cn - Co;
        } else {
            w[f] = 1;
            // OpenFOAM fvPatch::delta(): patch-normal component of Cf - C
            // for non-coupled patches.
            d = nf * dot(nf, g.faceCentres[f] - Co);
        }
        const scalar magD = std::max(mag(d), scalar(1e-300));
        dc[f] = 1 / magD;
        ndc[f] = 1 / std::max(dot(nf, d), scalar(0.05) * magD);
    }

    // Cell -> faces CSR, faces of each cell in increasing face order.
    // Faces of empty patches are left out: they carry no flux and every
    // consumer weighted them by zero (FvView::boundaryActive), so dropping
    // them only saves work (2D cases have about as many empty faces as
    // internal ones).
    std::vector<char> listed(nFaces_, 1);
    for (const Patch& p : patches_) {
        if (p.type != "empty") continue;
        for (label i = 0; i < p.size; ++i) listed[p.start + i] = 0;
    }
    std::vector<label> offsets(nCells_ + 1, 0);
    for (label f = 0; f < nFaces_; ++f) {
        if (listed[f]) ++offsets[mesh.owner[f] + 1];
    }
    for (label f = 0; f < nInternalFaces_; ++f) ++offsets[mesh.neighbour[f] + 1];
    for (label c = 0; c < nCells_; ++c) offsets[c + 1] += offsets[c];
    std::vector<label> cellFaces(offsets.back());
    std::vector<label> fill(offsets.begin(), offsets.end() - 1);
    for (label f = 0; f < nFaces_; ++f) {
        if (!listed[f]) continue;
        cellFaces[fill[mesh.owner[f]]++] = f;
        if (f < nInternalFaces_) cellFaces[fill[mesh.neighbour[f]]++] = f;
    }

    owner_.assign(mesh.owner);
    neighbour_.assign(mesh.neighbour);
    Sf_.assign(g.faceAreas);
    Cf_.assign(g.faceCentres);
    C_.assign(g.cellCentres);
    magSf_.assign(magSf);
    V_.assign(g.cellVolumes);
    weights_.assign(w);
    deltaCoeffs_.assign(dc);
    nonOrthDeltaCoeffs_.assign(ndc);
    cellFaceOffsets_.assign(offsets);
    cellFaces_.assign(cellFaces);
}

FvMeshView FvMesh::view() const {
    FvMeshView v;
    v.nCells = nCells_;
    v.nFaces = nFaces_;
    v.nInternalFaces = nInternalFaces_;
    v.owner = owner_.data();
    v.neighbour = neighbour_.data();
    v.Sf = Sf_.data();
    v.magSf = magSf_.data();
    v.Cf = Cf_.data();
    v.C = C_.data();
    v.V = V_.data();
    v.weights = weights_.data();
    v.deltaCoeffs = deltaCoeffs_.data();
    v.nonOrthDeltaCoeffs = nonOrthDeltaCoeffs_.data();
    v.cellFaceOffsets = cellFaceOffsets_.data();
    v.cellFaces = cellFaces_.data();
    return v;
}

}  // namespace vela
