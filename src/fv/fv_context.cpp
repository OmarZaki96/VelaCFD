// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_context.hpp"

#include <cmath>
#include <cstring>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/mesh/device_geometry.hpp"
#include "vela/parallel/ami_halo.hpp"
#include "vela/parallel/comm.hpp"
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
// Boundary faces with a given delta (FvMesh::boundaryCorrVecs).
void copyBoundaryCorrVecs(const FvMesh& mesh, Array<Vec3>& k) {
    const Array<Vec3>& b = mesh.boundaryCorrVecs();
    if (b.size() == 0) return;
    mem::copyBackendToBackend(k.data() + mesh.nInternalFaces(), b.data(), sizeof(Vec3) * b.size());
}
}  // namespace

void FvContext::buildAddressing() {
    const FvMesh& mesh = mesh_;
    // LDU addressing from the device owner/neighbour lists: the polyMesh
    // internal faces are two-sided faces, the coupled faces one-sided
    // interface entries (coefficient index = face index) from the patch
    // cell to the ghost's donor cells, or to the ghost's halo slot
    // (nCells + ghost) for ghosts without donors.
    {
        const FvMeshView v = mesh.view();
        const label nPI = mesh.nPolyInternalFaces();
        // The owners and neighbours change only with the face addressing.
        if (hostAddressingVersion_ != mesh.topologyVersion() ||
            hostOwner_.size() != static_cast<std::size_t>(v.nInternalFaces)) {
            Array<label> tmpO(v.nInternalFaces), tmpN(v.nInternalFaces);
            mem::copyBackendToBackend(tmpO.data(), v.owner, sizeof(label) * v.nInternalFaces);
            mem::copyBackendToBackend(tmpN.data(), v.neighbour, sizeof(label) * v.nInternalFaces);
            hostOwner_ = tmpO.toHost();
            hostNeighbour_ = tmpN.toHost();
            hostAddressingVersion_ = mesh.topologyVersion();
        }
        const std::vector<label>& o = hostOwner_;
        const Couplings& cp = mesh.couplings();
        linalg::InterfaceAddressing ifc;
        ifc.nCoeffs = cp.nGhosts;
        const bool weighted = cp.weighted();
        std::vector<char> uncovered(static_cast<std::size_t>(cp.nGhosts), 0);
        for (label g : cp.uncoveredGhosts) uncovered[static_cast<std::size_t>(g)] = 1;
        std::vector<char> raw(static_cast<std::size_t>(cp.nGhosts), 0);
        for (label g : cp.rawWeightGhosts) raw[static_cast<std::size_t>(g)] = 1;
        const bool shares = !cp.uncoveredGhosts.empty() || !cp.rawWeightGhosts.empty();
        for (label g = 0; g < cp.nGhosts; ++g) {
            // The placeholders of moving non-conformal couples: no entries.
            if (static_cast<std::size_t>(g) < cp.ghostPlaceholder.size() &&
                cp.ghostPlaceholder[static_cast<std::size_t>(g)])
                continue;
            const label row = o[nPI + g];
            const label d0 = cp.donorOffsets[g], d1 = cp.donorOffsets[g + 1];
            if (d0 == d1) {
                ifc.coeff.push_back(g);
                ifc.row.push_back(row);
                ifc.col.push_back(mesh.nCells() + g);
                if (weighted) ifc.weight.push_back(1);
                if (shares) ifc.diagShare.push_back(1);
            }
            scalar wSum = 0;
            if (raw[static_cast<std::size_t>(g)])
                for (label k = d0; k < d1; ++k) wSum += cp.donorWeights[k];
            for (label k = d0; k < d1; ++k) {
                ifc.coeff.push_back(g);
                ifc.row.push_back(row);
                ifc.col.push_back(cp.donorCells[k]);
                if (weighted) ifc.weight.push_back(cp.donorWeights[k]);
                if (shares)
                    ifc.diagShare.push_back(uncovered[static_cast<std::size_t>(g)] ? scalar(1)
                                            : wSum > 0                             ? cp.donorWeights[k] / wSum
                                                                                   : cp.donorWeights[k]);
            }
        }
        const auto faces = [&](std::vector<label>& lo, std::vector<label>& up) {
            lo.assign(hostOwner_.begin(), hostOwner_.begin() + nPI);
            up.assign(hostNeighbour_.begin(), hostNeighbour_.begin() + nPI);
        };
        std::vector<label> lo, up;
        if (ifc.empty() && ldu_ && ldu_->interfaces().empty() && lduFacesVersion_ == mesh.topologyVersion() &&
            ldu_->nCells() == mesh.nCells()) {
            // A moved mesh with the same faces and no couplings: the same
            // addressing, under a new identity.
            ldu_->renewId();
        } else if (ifc.empty()) {
            faces(lo, up);
            linalg::LduAddressing a(mesh.nCells(), lo, up);
            lduFacesVersion_ = mesh.topologyVersion();
            if (ldu_) {
                *ldu_ = std::move(a);
            } else {
                ldu_ = std::make_unique<linalg::LduAddressing>(std::move(a));
            }
        } else {
            // A moved mesh with the same faces: only the interface entries
            // change; they are added to the faces' addressing kept from
            // before (the same as building it from the faces again).
            if (!faceAddressing_ || faceAddressingVersion_ != mesh.topologyVersion()) {
                faces(lo, up);
                faceAddressing_ = std::make_unique<linalg::LduAddressing>(mesh.nCells(), lo, up);
                faceAddressingVersion_ = mesh.topologyVersion();
            }
            linalg::LduAddressing a = linalg::LduAddressing::withInterfaces(*faceAddressing_, std::move(ifc));
            lduFacesVersion_ = ~std::uint64_t(0);
            if (ldu_) {
                *ldu_ = std::move(a);
            } else {
                ldu_ = std::make_unique<linalg::LduAddressing>(std::move(a));
            }
        }
        // GAMG faceAreaPair weights of the internal faces, as OpenFOAM
        // defines them: |Sf/sqrt|Sf| * (1, 1.01, 1.02)|, i.e. the square
        // root of the area with a slight preference by direction (z, then
        // y, then x) that decides between faces of equal area. Without it
        // the face order decides, and on uniform block meshes the
        // aggregates come out shaped differently from OpenFOAM's (worse
        // coarse corrections; squareBend's epsilon went negative).
        // (faceAreaWeights magnitude: the plain areas, as VelaCFD used
        // before; fewer V-cycles on some meshes, e.g. pitzDaily.) Computed
        // on the device, where a moving mesh's geometry is, from the
        // geometry of this addressing (every move builds it again), and
        // only when GAMG agglomerates: kept, the two would take two scalars
        // per face for the whole run.
        const std::weak_ptr<const int> alive = alive_;
        const FvMesh* m = &mesh;
        ldu_->setFaceAreaSource([alive, m](bool magnitude) {
            if (alive.expired()) return std::vector<scalar>{};
            const FvMeshView mv = m->view();
            Array<scalar> w(mv.nInternalFaces);
            if (mv.nInternalFaces > 0)
                gamgFaceAreaWeights(mv.Sf, mv.nInternalFaces, magnitude ? nullptr : w.data(),
                                    magnitude ? w.data() : nullptr);
            return w.toHost();
        });
    }
}

FvContext::FvContext(const FvMesh& mesh) : mesh_(mesh), wedgeCacheTopology_(mesh.topologyVersion()) {
    autoGraphHint(mesh.view().nCells);
    buildAddressing();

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
        // Decomposed runs: of the whole mesh (a processor may hold no empty
        // faces, and every processor must solve the same components).
        for (int d = 0; d < 3; ++d) sum[d] = double(parallel::sum(scalar(sum[d])));
        total = double(parallel::sum(scalar(total)));
        for (int d = 0; d < 3; ++d) solveDir_[d] = !(total > 0 && sum[d] > 0.1 * total);
    }

    corrVecs_ = Array<Vec3>(mesh.nFaces());
    computeCorrVecs(mesh.view(), corrVecs_.data());
    copyBoundaryCorrVecs(mesh, corrVecs_);
}

void FvContext::meshMoved(std::shared_ptr<const parallel::AmiHalo> amiHalo) {
    // The addressing object keeps its address (matrices point to it); its
    // interface entries follow the new AMI donors, and the halo exchanges
    // (processor patches, split AMI patches with their new weights) are set
    // on it again.
    buildAddressing();
    if (amiHalo) amiHalo_ = std::move(amiHalo);
    setLduHalo();
    corrVecs_ = Array<Vec3>(mesh_.nFaces());
    computeCorrVecs(mesh_.view(), corrVecs_.data());
    copyBoundaryCorrVecs(mesh_, corrVecs_);
    lsInvDd_ = Array<scalar>();
    detail::invalidateGraphs();
    ++meshMoves_;
    // OpenFOAM computes a wedge's transforms in wedgePolyPatch::calcGeometry,
    // which runs when the mesh (and its topology) is built, not when its
    // points move: a moving wedge keeps the transforms of its first mesh.
    if (mesh_.topologyVersion() != wedgeCacheTopology_) {
        wedgeCache_.clear();
        wedgeCacheTopology_ = mesh_.topologyVersion();
    }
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

namespace {
// OpenFOAM v1912 leastSquaresVectors: sum over the faces of cell c of
// lambda_f |Sf|/|d|^2 d d, with lambda_f = 1 - w_f for the owner and w_f for
// the neighbour of an internal (or coupled) face and 1 on a boundary face.
VELA_HD void lsDd(const FvView& v, label c, scalar dd[6]) {
    for (int i = 0; i < 6; ++i) dd[i] = 0;
    for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
        const label f = v.m.cellFaces[k];
        if (v.active(f) == 0) continue;
        const Vec3 d = lsDelta(v, c, f);
        const scalar w = lsFaceWeight(v, c, f) / magSqr(d);
        dd[0] += w * d.x * d.x;
        dd[1] += w * d.x * d.y;
        dd[2] += w * d.x * d.z;
        dd[3] += w * d.y * d.y;
        dd[4] += w * d.y * d.z;
        dd[5] += w * d.z * d.z;
    }
}
}  // namespace

void FvContext::leastSquares() const {
    if (!lsInvDd_.empty()) return;
    lsInvDd_ = Array<scalar>(6 * nCells());
    if (nCells() == 0) return;
    const FvView v = view();
    scalar* out = lsInvDd_.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            // OpenFOAM's inv(symmTensorField): diagonal components that are
            // negligible in the first cell (the empty direction of 2D cases)
            // get 1 added in every cell before the inversion and subtracted
            // from the inverse after it.
            scalar d0[6], dd[6];
            lsDd(v, 0, d0);
            lsDd(v, c, dd);
            const scalar scale =
                d0[0] * d0[0] + d0[3] * d0[3] + d0[5] * d0[5] + 2 * (d0[1] * d0[1] + d0[2] * d0[2] + d0[4] * d0[4]);
            const scalar rx = d0[0] * d0[0] / scale < scalar(1e-15) ? 1 : 0;
            const scalar ry = d0[3] * d0[3] / scale < scalar(1e-15) ? 1 : 0;
            const scalar rz = d0[5] * d0[5] / scale < scalar(1e-15) ? 1 : 0;
            const scalar xx = dd[0] + rx, xy = dd[1], xz = dd[2], yy = dd[3] + ry, yz = dd[4], zz = dd[5] + rz;
            const scalar c00 = yy * zz - yz * yz, c01 = xz * yz - xy * zz, c02 = xy * yz - xz * yy;
            const scalar c11 = xx * zz - xz * xz, c12 = xy * xz - xx * yz, c22 = xx * yy - xy * xy;
            const scalar det = xx * c00 + xy * c01 + xz * c02;
            out[6 * c + 0] = c00 / det - rx;
            out[6 * c + 1] = c01 / det;
            out[6 * c + 2] = c02 / det;
            out[6 * c + 3] = c11 / det - ry;
            out[6 * c + 4] = c12 / det;
            out[6 * c + 5] = c22 / det - rz;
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
            T s;
            if (g.donorTransform) {
                auto value = [&](label k) {
                    const label dt = g.donorTransform[k];
                    return dt >= 0 ? transform(g.transforms[dt], x[g.donorCells[k]]) : x[g.donorCells[k]];
                };
                s = g.donorWeights[d0] * value(d0);
                for (label k = d0 + 1; k < d1; ++k) s += g.donorWeights[k] * value(k);
            } else {
                s = g.donorWeights[d0] * x[g.donorCells[d0]];
                for (label k = d0 + 1; k < d1; ++k) s += g.donorWeights[k] * x[g.donorCells[k]];
            }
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
    if (!ghostPins_.empty()) {
        const auto it = ghostPins_.find(static_cast<const void*>(x));
        if (it != ghostPins_.end() && !it->second.values.empty())
            mem::copyBackendToBackend(reinterpret_cast<unsigned char*>(x) + it->second.offset, it->second.values.data(),
                                      it->second.values.bytes());
    }
}

template <class T>
void FvContext::pinGhosts(const T* x, label first, const std::vector<T>& values) const {
    GhostPin& p = ghostPins_[static_cast<const void*>(x)];
    p.offset = sizeof(T) * static_cast<std::size_t>(nCells() + first);
    std::vector<unsigned char> bytes(values.size() * sizeof(T));
    if (!values.empty()) std::memcpy(bytes.data(), values.data(), bytes.size());
    p.values.assign(bytes);
}

label FvContext::nProcessorGhosts() const { return halo_ ? halo_->nGhosts() : 0; }

void FvContext::unpinGhosts(const void* x) const {
    if (!ghostPins_.empty()) ghostPins_.erase(x);
}

void FvContext::exchangeProcessorFaces(const scalar* send, scalar* recv) const {
    if (!halo_) return;
    if (!faceHalo_) faceHalo_ = halo_->faceSlots();
    faceHalo_->updateInto(send, recv);
}

void FvContext::setProcessorHalo(std::shared_ptr<const parallel::ProcessorHalo> halo, label ghostOffset) {
    halo_ = std::move(halo);
    faceHalo_.reset();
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
template void FvContext::pinGhosts<scalar>(const scalar*, label, const std::vector<scalar>&) const;
template void FvContext::pinGhosts<Vec3>(const Vec3*, label, const std::vector<Vec3>&) const;
template void FvContext::pinGhosts<Tensor>(const Tensor*, label, const std::vector<Tensor>&) const;
template void FvContext::fillGhosts<scalar>(scalar*) const;
template void FvContext::fillGhosts<Vec3>(Vec3*) const;
template void FvContext::fillGhosts<Tensor>(Tensor*) const;
template void FvContext::fillGhosts<SymmTensor>(SymmTensor*) const;
template void FvContext::fillGhosts<SymmTensorGrad>(SymmTensorGrad*) const;

// ------------------------------------------------------------ registry
void FieldRegistry::add(const VolField<scalar>& f) { scalars_[f.name()] = &f; }
void FieldRegistry::add(const VolField<Vec3>& f) { vectors_[f.name()] = &f; }
void FieldRegistry::add(const SurfaceField<scalar>& f) { surfaces_[f.name()] = &f; }
void FieldRegistry::add(const VolField<Tensor>& f) { tensors_[f.name()] = &f; }
void FieldRegistry::add(const VolField<SymmTensor>& f) { symmTensors_[f.name()] = &f; }
void FieldRegistry::remove(const std::string& name) {
    scalars_.erase(name);
    vectors_.erase(name);
    surfaces_.erase(name);
    tensors_.erase(name);
    symmTensors_.erase(name);
}
const VolField<scalar>* FieldRegistry::scalarField(const std::string& name) const {
    const auto it = scalars_.find(name);
    if (it != scalars_.end()) return it->second;
    const auto c = computedScalars_.find(name);
    return c == computedScalars_.end() ? nullptr : c->second();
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
const VolField<SymmTensor>* FieldRegistry::symmTensorField(const std::string& name) const {
    const auto it = symmTensors_.find(name);
    return it == symmTensors_.end() ? nullptr : it->second;
}

}  // namespace vela::fv
