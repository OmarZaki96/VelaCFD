// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_context.hpp"

#include <cmath>

#include "vela/core/exec.hpp"
#include "vela/fv/vol_field.hpp"

namespace vela::fv {

namespace {
// Non-orthogonal correction vectors (free function: nvcc forbids extended
// lambdas in constructors).
void computeCorrVecs(const FvMeshView m, Vec3* k) {
    parallel_for(
        m.nFaces, VELA_LAMBDA(label f) {
            if (f < m.nInternalFaces) {
                const Vec3 n = m.Sf[f] / m.magSf[f];
                const Vec3 d = m.C[m.neighbour[f]] - m.C[m.owner[f]];
                k[f] = n - d * m.nonOrthDeltaCoeffs[f];
            } else {
                k[f] = Vec3{0, 0, 0};
            }
        });
}
}  // namespace

FvContext::FvContext(const FvMesh& mesh) : mesh_(mesh) {
    // LDU addressing from the device owner/neighbour lists.
    {
        const FvMeshView v = mesh.view();
        Array<label> tmpO(v.nInternalFaces), tmpN(v.nInternalFaces);
        mem::copyBackendToBackend(tmpO.data(), v.owner, sizeof(label) * v.nInternalFaces);
        mem::copyBackendToBackend(tmpN.data(), v.neighbour, sizeof(label) * v.nInternalFaces);
        ldu_ = std::make_unique<linalg::LduAddressing>(mesh.nCells(), tmpO.toHost(), tmpN.toHost());
        const auto& Sf = mesh.hostGeometry().faceAreas;
        std::vector<scalar> a(v.nInternalFaces);
        for (label f = 0; f < v.nInternalFaces; ++f) a[f] = mag(Sf[f]);
        ldu_->setFaceAreas(std::move(a));
    }

    const label nif = mesh.nInternalFaces();
    std::vector<scalar> act(mesh.nFaces() - nif, scalar(1));
    for (const Patch& p : mesh.patches()) {
        if (p.type == "empty") {
            for (label i = 0; i < p.size; ++i) act[p.start - nif + i] = 0;
        }
    }
    boundaryActive_.assign(act);

    // Empty directions: the dominant normal component of empty faces.
    {
        const auto& Sf = mesh.hostGeometry().faceAreas;
        double sum[3] = {0, 0, 0}, total = 0;
        for (const Patch& p : mesh.patches()) {
            if (p.type != "empty") continue;
            for (label i = 0; i < p.size; ++i) {
                const Vec3& s = Sf[p.start + i];
                const double m = mag(s);
                sum[0] += std::abs(s.x) / m;
                sum[1] += std::abs(s.y) / m;
                sum[2] += std::abs(s.z) / m;
                total += 1;
            }
        }
        for (int d = 0; d < 3; ++d) solveDir_[d] = !(total > 0 && sum[d] > 0.1 * total);
    }

    corrVecs_ = Array<Vec3>(mesh.nFaces());
    computeCorrVecs(mesh.view(), corrVecs_.data());
}

label FvContext::patchIndex(const std::string& name) const {
    const auto& ps = mesh_.patches();
    for (std::size_t i = 0; i < ps.size(); ++i) {
        if (ps[i].name == name) return static_cast<label>(i);
    }
    return -1;
}

FvView FvContext::view() const {
    FvView v;
    v.m = mesh_.view();
    v.nBoundaryFaces = nBoundaryFaces();
    v.boundaryActive = boundaryActive_.data();
    v.corrVecs = corrVecs_.data();
    v.lsInvDd = lsInvDd_.empty() ? nullptr : lsInvDd_.data();
    return v;
}

void FvContext::leastSquares() const {
    if (!lsInvDd_.empty()) return;
    lsInvDd_ = Array<scalar>(6 * nCells());
    const FvView v = view();
    scalar* out = lsInvDd_.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                const scalar a = v.active(f);
                if (a == 0) continue;
                const Vec3 d = v.delta(f);
                const scalar w = scalar(1) / magSqr(d);
                xx += w * d.x * d.x;
                xy += w * d.x * d.y;
                xz += w * d.x * d.z;
                yy += w * d.y * d.y;
                yz += w * d.y * d.z;
                zz += w * d.z * d.z;
            }
            // Directions with no information (2D/1D cases) get a unit entry,
            // like OpenFOAM's inv(symmTensorField); their gradient is then 0.
            const scalar trace = xx + yy + zz;
            const scalar eps = scalar(1e-9) * trace;
            if (xx < eps) xx += trace;
            if (yy < eps) yy += trace;
            if (zz < eps) zz += trace;
            const scalar c00 = yy * zz - yz * yz, c01 = xz * yz - xy * zz, c02 = xy * yz - xz * yy;
            const scalar c11 = xx * zz - xz * xz, c12 = xy * xz - xx * yz, c22 = xx * yy - xy * xy;
            const scalar det = xx * c00 + xy * c01 + xz * c02;
            const scalar id = scalar(1) / det;
            out[6 * c + 0] = c00 * id;
            out[6 * c + 1] = c01 * id;
            out[6 * c + 2] = c02 * id;
            out[6 * c + 3] = c11 * id;
            out[6 * c + 4] = c12 * id;
            out[6 * c + 5] = c22 * id;
        });
}

// ------------------------------------------------------------ registry
void FieldRegistry::add(const VolField<scalar>& f) { scalars_[f.name()] = &f; }
void FieldRegistry::add(const VolField<Vec3>& f) { vectors_[f.name()] = &f; }
void FieldRegistry::add(const SurfaceField<scalar>& f) { surfaces_[f.name()] = &f; }
void FieldRegistry::remove(const std::string& name) {
    scalars_.erase(name);
    vectors_.erase(name);
    surfaces_.erase(name);
}
const VolField<scalar>* FieldRegistry::scalarField(const std::string& name) const {
    const auto it = scalars_.find(name);
    return it == scalars_.end() ? nullptr : it->second;
}
const VolField<Vec3>* FieldRegistry::vectorField(const std::string& name) const {
    const auto it = vectors_.find(name);
    return it == vectors_.end() ? nullptr : it->second;
}
const SurfaceField<scalar>* FieldRegistry::surfaceScalar(const std::string& name) const {
    const auto it = surfaces_.find(name);
    return it == surfaces_.end() ? nullptr : it->second;
}

}  // namespace vela::fv
