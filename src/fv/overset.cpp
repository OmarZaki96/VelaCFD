// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/overset.hpp"

#include <algorithm>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_context.hpp"

namespace vela::fv {

namespace {

template <class T>
void interpolateKernel(label nInterp, const label* cells, const label* offs, const label* donors, const scalar* w,
                       const scalar* factor, const T* work, T* psi) {
    parallel_for(
        nInterp, VELA_LAMBDA(label i) {
            const label c = cells[i];
            T s{};
            for (label k = offs[c]; k < offs[c + 1]; ++k) s += w[k] * work[donors[k]];
            const scalar f = factor[c];
            psi[c] = (scalar(1) - f) * psi[c] + f * s;
        });
}

template <class T>
void copyKernel(label n, const T* a, T* b) {
    parallel_for(n, VELA_LAMBDA(label i) { b[i] = a[i]; });
}

}  // namespace

Overset::Overset(const FvContext& ctx, std::vector<label> zoneID, overset::InverseDistanceSettings settings)
    : ctx_(ctx), zoneID_(std::move(zoneID)), settings_(settings) {
    if (static_cast<label>(zoneID_.size()) != ctx.nCells()) {
        throw std::runtime_error("overset: zoneID has " + std::to_string(zoneID_.size()) + " values, the mesh " +
                                 std::to_string(ctx.nCells()) + " cells");
    }
    if (ctx.nGhosts() > 0) {
        throw std::runtime_error("overset: coupled patches (cyclic, AMI, processor) are not supported yet");
    }
    // OpenFOAM's inverseDistance nonInterpolatedFields.
    for (const char* n : {"cellInterpolationWeight", "cellTypes", "maxMagWeight", "cellDisplacement",
                          "grad(cellDisplacement)"}) {
        suppressed_.insert(n);
    }
}

bool Overset::suppressed(const std::string& name) const {
    std::string b = name;
    while (b.size() > 2 && b.compare(b.size() - 2, 2, "_0") == 0) b.resize(b.size() - 2);
    return suppressed_.count(b) != 0;
}

void Overset::update(const PolyMesh& mesh, const MeshGeometry& geometry) {
    const std::vector<label> previous = updated_ ? stencil_.cellTypes : std::vector<label>{};
    stencil_ = overset::inverseDistance(mesh, geometry, zoneID_, previous, settings_);
    updated_ = true;
    const label n = ctx_.nCells();
    std::vector<scalar> factor(static_cast<std::size_t>(n), scalar(0));
    for (label c : stencil_.interpolationCells) factor[c] = stencil_.interpolationWeight[c];
    cellTypesD_.assign(stencil_.cellTypes);
    factorD_.assign(factor);
    interpCellsD_.assign(stencil_.interpolationCells);
    offsetsD_.assign(stencil_.stencilOffsets);
    donorsD_.assign(stencil_.stencilCells);
    weightsD_.assign(stencil_.stencilWeights);

    // Extended addressing (OpenFOAM fvMeshPrimitiveLduAddressing::
    // addAddressing): a stencil entry whose cells already share a face uses
    // it; otherwise a new face (min, max) is appended. The faces are then put
    // in upper-triangular order (by lower cell, then upper cell, stable).
    const linalg::LduAddressing& base = ctx_.ldu();
    if (!base.interfaces().empty()) {
        throw std::runtime_error("overset: coupled patches (cyclic, AMI, processor) are not supported yet");
    }
    nBaseCoeffs_ = base.nCoeffs();
    const std::vector<label>& bl = base.hostLower();
    const std::vector<label>& bu = base.hostUpper();
    const label nf0 = static_cast<label>(bl.size());
    // triIndex: the face of (min, max) in the base addressing.
    std::vector<label> start(static_cast<std::size_t>(n) + 1, 0);
    for (label f = 0; f < nf0; ++f) ++start[bl[f] + 1];
    for (label c = 0; c < n; ++c) start[c + 1] += start[c];
    auto triIndex = [&](label a, label b) -> label {
        const label lo = std::min(a, b), hi = std::max(a, b);
        for (label f = start[lo]; f < start[lo + 1]; ++f)
            if (bu[f] == hi) return f;
        return -1;
    };
    std::vector<label> lower(bl), upper(bu);
    const label nEntries = static_cast<label>(stencil_.stencilCells.size());
    std::vector<label> entryFace(static_cast<std::size_t>(nEntries));
    std::vector<label> entryUpper(static_cast<std::size_t>(nEntries));
    for (label c = 0; c < n; ++c) {
        for (label k = stencil_.stencilOffsets[c]; k < stencil_.stencilOffsets[c + 1]; ++k) {
            const label d = stencil_.stencilCells[k];
            label f = triIndex(c, d);
            if (f < 0) {
                f = static_cast<label>(lower.size());
                lower.push_back(std::min(c, d));
                upper.push_back(std::max(c, d));
            }
            entryFace[k] = f;
            entryUpper[k] = c < d ? 1 : 0;
        }
    }
    const label nf = static_cast<label>(lower.size());
    std::vector<label> order(static_cast<std::size_t>(nf));
    for (label f = 0; f < nf; ++f) order[f] = f;
    std::stable_sort(order.begin(), order.end(), [&](label a, label b) {
        return lower[a] != lower[b] ? lower[a] < lower[b] : upper[a] < upper[b];
    });
    std::vector<label> oldToNew(static_cast<std::size_t>(nf));
    std::vector<label> newLower(static_cast<std::size_t>(nf)), newUpper(static_cast<std::size_t>(nf));
    for (label i = 0; i < nf; ++i) {
        oldToNew[order[i]] = i;
        newLower[i] = lower[order[i]];
        newUpper[i] = upper[order[i]];
    }
    for (label& f : entryFace) f = oldToNew[f];
    faceMapD_.assign(std::vector<label>(oldToNew.begin(), oldToNew.begin() + nf0));
    entryFacesD_.assign(entryFace);
    entryUpperD_.assign(entryUpper);
    extended_ = std::make_unique<linalg::LduAddressing>(n, newLower, newUpper);
}

template <class T>
void Overset::interpolate(T* psi) const {
    const label nI = static_cast<label>(stencil_.interpolationCells.size());
    if (nI == 0) return;
    const label n = ctx_.nCells();
    Array<T> work(n);
    copyKernel(n, static_cast<const T*>(psi), work.data());
    interpolateKernel(nI, interpCellsD_.data(), offsetsD_.data(), donorsD_.data(), weightsD_.data(), factorD_.data(),
                      static_cast<const T*>(work.data()), psi);
}

template void Overset::interpolate<scalar>(scalar*) const;
template void Overset::interpolate<Vec3>(Vec3*) const;
template void Overset::interpolate<Tensor>(Tensor*) const;

}  // namespace vela::fv
