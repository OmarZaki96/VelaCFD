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
    // The poly geometry of the given faces and cells only, written into g
    // (sized for the whole mesh; the other entries are left as they are).
    void gatherInto(const Array<label>& faces, const Array<label>& cells, MeshGeometry& g) const;

    // The FvMesh arrays of the last compute (FvMesh::build's numbering and
    // formulas): faces in polyFace order, ghost cells after the cells.
    struct FvArrays {
        label nCells = 0, nGhosts = 0, nFaces = 0, nInternalFaces = 0;
        const label* polyFace = nullptr;
        const label* owner = nullptr;
        const label* neighbour = nullptr;
        const scalar* coupledWeight = nullptr;   // per ghost
        const Vec3* coupledDelta = nullptr;      // per ghost
        const label* ghostVolumeCell = nullptr;  // per ghost: the cell whose volume it takes
        Vec3 *Sf = nullptr, *Cf = nullptr, *C = nullptr;
        scalar *V = nullptr, *magSf = nullptr, *weights = nullptr, *deltaCoeffs = nullptr,
               *nonOrthDeltaCoeffs = nullptr, *sweptVolumes = nullptr;
    };
    void assemble(const FvArrays& a) const;
    // Faces whose poly geometry the non-conformal stitch changed (poly
    // numbering): set before assemble.
    void setPolyFaces(const std::vector<label>& faces, const std::vector<Vec3>& Sf, const std::vector<Vec3>& Cf);
    // FvMesh faces with their own geometry after assemble (FvMesh::build's
    // stitched ghost faces, kind 1, and error faces, kind 3): their areas,
    // centres and coefficients; error faces sweep no volume.
    struct FaceOverrides {
        std::vector<label> faces;
        std::vector<int> kinds;
        std::vector<Vec3> Sf, Cf;
    };
    static void applyOverrides(const FaceOverrides& o, const FvArrays& a);
    std::vector<scalar> sweptVolumes() const { return sv_.toHost(); }
    // Whether the last compute was for exactly these points (bit for bit).
    bool computedAt(const std::vector<Vec3>& p) const;
    // The points of the last compute, on the backend.
    const Array<Vec3>& points() const { return p1_; }
    // The poly cell and face centres of the last compute, on the backend.
    const Array<Vec3>& cellCentres() const { return C_; }
    const Array<Vec3>& faceCentres() const { return Cf_; }

private:
    label nP_ = 0, nF_ = 0, nIF_ = 0, nC_ = 0;
    Array<label> faceOff_, faceVerts_, ownOff_, ownFaces_, neiOff_, neiFaces_;
    Array<Vec3> p0_, p1_, Cf_, Sf_, C_;
    Array<scalar> V_, sv_;
    std::vector<Vec3> hp0_, hp1_;  // the points of the last compute
};

// GAMG faceAreaPair weights of the first n faces (|Sf/sqrt|Sf| * (1, 1.01,
// 1.02)|) and the face area magnitudes, on the backend, bit for bit the
// host's (FvContext).
// Sf[faces[i]] = areas[i], magSf[faces[i]] = mags[i] on the backend.
void scatterFaceAreas(Vec3* Sf, scalar* magSf, const std::vector<label>& faces, const std::vector<Vec3>& areas,
                      const std::vector<scalar>& mags);

void gamgFaceAreaWeights(const Vec3* Sf, label n, scalar* weights, scalar* magnitudes);

// movingWallVelocity on faces start .. start+n-1: Up = (Cf - Cf0)/dt (zero; Cf0 per patch face, from 0)
// when atRest) with its normal component replaced by the mesh flux's,
// meshPhi/(|Sf| + 1e-300); written to up[0 .. n-1].
void movingWallVelocity(const Vec3* Cf, const Vec3* Cf0, const Vec3* Sf, const scalar* meshPhi, label start, label n,
                        scalar dt, bool atRest, Vec3* up);

}  // namespace vela
