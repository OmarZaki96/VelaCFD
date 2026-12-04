// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_context.hpp"

#include <cmath>

#include "vela/core/exec.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/parallel/ami_halo.hpp"
#include "vela/parallel/processor_patches.hpp"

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
    autoGraphHint(mesh.view().nCells);
    // LDU addressing from the device owner/neighbour lists: the polyMesh
    // internal faces are two-sided faces, the coupled faces one-sided
    // interface entries (coefficient index = face index) from the patch
    // cell to the ghost's donor cells, or to the ghost's halo slot
    // (nCells + ghost) for ghosts without donors.
    {
        const FvMeshView v = mesh.view();
        const label nPI = mesh.nPolyInternalFaces();
        Array<label> tmpO(v.nInternalFaces), tmpN(v.nInternalFaces);
        mem::copyBackendToBackend(tmpO.data(), v.owner, sizeof(label) * v.nInternalFaces);
        mem::copyBackendToBackend(tmpN.data(), v.neighbour, sizeof(label) * v.nInternalFaces);
        std::vector<label> o = tmpO.toHost(), n = tmpN.toHost();
        const Couplings& cp = mesh.couplings();
        linalg::InterfaceAddressing ifc;
        ifc.nCoeffs = cp.nGhosts;
        const bool weighted = cp.weighted();
        std::vector<char> uncovered(static_cast<std::size_t>(cp.nGhosts), 0);
        for (label g : cp.uncoveredGhosts) uncovered[static_cast<std::size_t>(g)] = 1;
        for (label g = 0; g < cp.nGhosts; ++g) {
            const label row = o[nPI + g];
            const label d0 = cp.donorOffsets[g], d1 = cp.donorOffsets[g + 1];
            if (d0 == d1) {
                ifc.coeff.push_back(g);
                ifc.row.push_back(row);
                ifc.col.push_back(mesh.nCells() + g);
                if (weighted) ifc.weight.push_back(1);
                if (!cp.uncoveredGhosts.empty()) ifc.diagShare.push_back(1);
            }
            for (label k = d0; k < d1; ++k) {
                ifc.coeff.push_back(g);
                ifc.row.push_back(row);
                ifc.col.push_back(cp.donorCells[k]);
                if (weighted) ifc.weight.push_back(cp.donorWeights[k]);
                if (!cp.uncoveredGhosts.empty())
                    ifc.diagShare.push_back(uncovered[static_cast<std::size_t>(g)] ? scalar(1) : cp.donorWeights[k]);
            }
        }
        o.resize(nPI);
        n.resize(nPI);
        if (ifc.empty()) {
            ldu_ = std::make_unique<linalg::LduAddressing>(mesh.nCells(), o, n);
        } else {
            ldu_ = std::make_unique<linalg::LduAddressing>(mesh.nCells(), o, n, std::move(ifc));
        }
        // GAMG faceAreaPair weights of the internal faces, as OpenFOAM
        // defines them: |Sf/sqrt|Sf| * (1, 1.01, 1.02)|, i.e. the square
        // root of the area with a slight preference by direction (z, then
        // y, then x) that decides between faces of equal area. Without it
        // the face order decides, and on uniform block meshes the
        // aggregates come out shaped differently from OpenFOAM's (worse
        // coarse corrections; squareBend's epsilon went negative).
        const auto& Sf = mesh.hostGeometry().faceAreas;
        // (faceAreaWeights magnitude: the plain areas, as VelaCFD used
        // before; fewer V-cycles on some meshes, e.g. pitzDaily.)
        std::vector<scalar> a(v.nInternalFaces), am(v.nInternalFaces);
        for (label f = 0; f < v.nInternalFaces; ++f) {
            const Vec3 s = Sf[f];
            const scalar m = mag(s);
            const scalar r = m > 0 ? 1 / std::sqrt(m) : scalar(0);
            a[f] = mag(Vec3{s.x * r, s.y * r * scalar(1.01), s.z * r * scalar(1.02)});
            am[f] = m;
        }
        ldu_->setFaceAreas(std::move(a), std::move(am));
    }

    const label nif = mesh.nInternalFaces();
    std::vector<scalar> act(mesh.nFaces() - nif, scalar(1));
    for (label pi = 0; pi < static_cast<label>(mesh.patches().size()); ++pi) {
        const Patch& p = mesh.patches()[pi];
        if (p.type == "empty" || mesh.coupledPatch(pi)) {
            for (label i = 0; i < p.size; ++i) act[p.start - nif + i] = 0;
        }
    }
    boundaryActive_.assign(act);
    nActiveBoundaryFaces_ = static_cast<label>(act.size());
    while (nActiveBoundaryFaces_ > 0 && act[nActiveBoundaryFaces_ - 1] == 0) --nActiveBoundaryFaces_;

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
    v.nActiveBoundaryFaces = nActiveBoundaryFaces_;
    v.nActiveFaces = v.m.nInternalFaces + nActiveBoundaryFaces_;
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

// ------------------------------------------------------------- ghosts
namespace {
template <class T>
void fillGhostsKernel(const GhostView g, T* x) {
    parallel_for(
        g.nGhosts, VELA_LAMBDA(label i) {
            const label d0 = g.donorOffsets[i], d1 = g.donorOffsets[i + 1];
            if (d1 == d0) {
                // Halo ghost, already filled: rotated (split cyclicAMI).
                const label t = g.transform[i];
                if (t >= 0) x[g.nCells + i] = transform(g.transforms[t], x[g.nCells + i]);
                return;
            }
            T s = g.donorWeights[d0] * x[g.donorCells[d0]];
            for (label k = d0 + 1; k < d1; ++k) s += g.donorWeights[k] * x[g.donorCells[k]];
            const label t = g.transform[i];
            if (t >= 0) s = transform(g.transforms[t], s);
            x[g.nCells + i] = s;
        });
}
}  // namespace

template <class T>
void FvContext::fillGhosts(T* x) const {
    if (halo_) halo_->update(x, haloOffset_);  // collective: before any early return
    if (amiHalo_) amiHalo_->update(x);
    if (mesh_.nGhosts() == 0) return;
    fillGhostsKernel(mesh_.ghostView(), x);
}

void FvContext::setProcessorHalo(std::shared_ptr<const parallel::ProcessorHalo> halo, label ghostOffset) {
    halo_ = std::move(halo);
    haloOffset_ = ghostOffset;
    setLduHalo();
}

void FvContext::setAmiHalo(std::shared_ptr<const parallel::AmiHalo> halo) {
    amiHalo_ = std::move(halo);
    setLduHalo();
}

void FvContext::setLduHalo() {
    std::vector<std::shared_ptr<const linalg::HaloExchange>> parts;
    if (halo_) parts.push_back(parallel::makeLduHalo(halo_, haloOffset_));
    if (amiHalo_) parts.push_back(parallel::makeLduHalo(amiHalo_));
    if (!parts.empty()) ldu_->setHaloExchange(parallel::combineHalos(std::move(parts)));
}
template void FvContext::fillGhosts<scalar>(scalar*) const;
template void FvContext::fillGhosts<Vec3>(Vec3*) const;
template void FvContext::fillGhosts<Tensor>(Tensor*) const;

// ------------------------------------------------------------ registry
void FieldRegistry::add(const VolField<scalar>& f) { scalars_[f.name()] = &f; }
void FieldRegistry::add(const VolField<Vec3>& f) { vectors_[f.name()] = &f; }
void FieldRegistry::add(const SurfaceField<scalar>& f) { surfaces_[f.name()] = &f; }
void FieldRegistry::add(const VolField<Tensor>& f) { tensors_[f.name()] = &f; }
void FieldRegistry::remove(const std::string& name) {
    scalars_.erase(name);
    vectors_.erase(name);
    surfaces_.erase(name);
    tensors_.erase(name);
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
const VolField<Tensor>* FieldRegistry::tensorField(const std::string& name) const {
    const auto it = tensors_.find(name);
    return it == tensors_.end() ? nullptr : it->second;
}

}  // namespace vela::fv
