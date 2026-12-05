// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/overset.hpp"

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

    // Extended addressing: the base faces and interfaces, then one
    // one-sided entry per stencil entry.
    const linalg::LduAddressing& base = ctx_.ldu();
    linalg::InterfaceAddressing ifc = base.interfaces();
    nBaseCoeffs_ = base.nCoeffs();
    const label nEntries = static_cast<label>(stencil_.stencilCells.size());
    std::vector<label> rows(static_cast<std::size_t>(nEntries));
    const bool weighted = !ifc.weight.empty(), shared = !ifc.diagShare.empty();
    for (label c = 0; c < n; ++c) {
        for (label k = stencil_.stencilOffsets[c]; k < stencil_.stencilOffsets[c + 1]; ++k) {
            ifc.coeff.push_back(ifc.nCoeffs + k);
            ifc.row.push_back(c);
            ifc.col.push_back(stencil_.stencilCells[k]);
            if (weighted) ifc.weight.push_back(1);
            if (shared) ifc.diagShare.push_back(1);
            rows[k] = c;
        }
    }
    ifc.nCoeffs += nEntries;
    entryRowsD_.assign(rows);
    extended_ = std::make_unique<linalg::LduAddressing>(n, base.hostLower(), base.hostUpper(), std::move(ifc));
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
