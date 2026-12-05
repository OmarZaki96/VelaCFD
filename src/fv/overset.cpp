// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/overset.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>
#include <vector>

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

// phi[faces[i]] *= s[i] (oversetAdjustPhi's second pass).
void scaleFacesKernel(label n, const label* faces, const scalar* s, scalar* phi) {
    parallel_for(n, VELA_LAMBDA(label i) { phi[faces[i]] *= s[i]; });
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
    // OpenFOAM's nonInterpolatedFields of the stencil method.
    for (const char* n : {"cellInterpolationWeight", "cellTypes", "cellDisplacement", "grad(cellDisplacement)"}) {
        suppressed_.insert(n);
    }
    if (settings_.method == "cellVolumeWeight") {
        suppressed_.insert("surfaceIntegrate((((viscosity*faceDiffusivity)*magSf)*snGradCorr(cellDisplacement)))");
    } else {
        suppressed_.insert("maxMagWeight");
    }
}

bool Overset::suppressed(const std::string& name) const {
    std::string b = name;
    while (b.size() > 2 && b.compare(b.size() - 2, 2, "_0") == 0) b.resize(b.size() - 2);
    return suppressed_.count(b) != 0;
}

void Overset::update(const PolyMesh& mesh, const MeshGeometry& geometry) {
    const std::vector<label> previous = updated_ ? stencil_.cellTypes : std::vector<label>{};
    stencil_ = settings_.method == "cellVolumeWeight"
                   ? overset::cellVolumeWeight(mesh, geometry, zoneID_, previous, settings_.layerRelax)
                   : overset::inverseDistance(mesh, geometry, zoneID_, previous, settings_);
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

    fringeFaces_.clear();
    fringeZone_.clear();
    fringeSign_.clear();
    const std::vector<label>& ct = stencil_.cellTypes;
    for (label f = 0; f < static_cast<label>(mesh.neighbour.size()); ++f) {
        const label to = ct[mesh.owner[f]], tn = ct[mesh.neighbour[f]];
        const bool ownCalc = to == overset::calculated && tn == overset::interpolated;
        const bool neiCalc = to == overset::interpolated && tn == overset::calculated;
        if (!ownCalc && !neiCalc) continue;
        fringeFaces_.push_back(f);
        fringeSign_.push_back(ownCalc ? 1 : -1);
        fringeZone_.push_back(zoneID_[mesh.owner[f]]);
    }
    fringeFacesD_.assign(fringeFaces_);
    owner_ = mesh.owner;
    neighbour_ = mesh.neighbour;
}

void Overset::stabiliseNorm(std::vector<scalar>& norm) const {
    constexpr scalar kSmall = scalar(1e-15), kGreat = scalar(1e15);
    const label n = static_cast<label>(norm.size());
    bool any = false;
    for (scalar x : norm) any = any || x * x < kSmall * kSmall;
    if (!any) return;
    const std::vector<label>& types = stencil_.cellTypes;
    const label nFaces = static_cast<label>(owner_.size());
    const label nIn = static_cast<label>(neighbour_.size());
    // primitiveMesh::cells(): owned faces, then neighboured faces.
    std::vector<label> off(static_cast<std::size_t>(n) + 1, 0);
    for (label f = 0; f < nFaces; ++f) ++off[owner_[f] + 1];
    for (label f = 0; f < nIn; ++f) ++off[neighbour_[f] + 1];
    for (label c = 0; c < n; ++c) off[c + 1] += off[c];
    std::vector<label> cf(static_cast<std::size_t>(off[n]));
    {
        std::vector<label> fill(off.begin(), off.end() - 1);
        for (label f = 0; f < nFaces; ++f) cf[fill[owner_[f]]++] = f;
        for (label f = 0; f < nIn; ++f) cf[fill[neighbour_[f]]++] = f;
    }
    std::vector<scalar> ext(norm);
    for (label c = 0; c < n; ++c)
        if (types[c] == overset::hole) ext[c] = -kGreat;
    std::vector<char> isFront(static_cast<std::size_t>(nFaces), 0);
    for (label f = 0; f < nIn; ++f) {
        if ((types[owner_[f]] == overset::hole) != (types[neighbour_[f]] == overset::hole)) isFront[f] = 1;
    }
    // A plain boundary face's neighbour value is its own cell's.
    auto nbrOf = [&](label f, label c, const std::vector<scalar>& e) {
        return f < nIn ? e[owner_[f] == c ? neighbour_[f] : owner_[f]] : e[owner_[f]];
    };
    auto cellAverage = [&](label c, const std::vector<scalar>& e, std::vector<char>& front) {
        scalar avg = 0;
        label cnt = 0;
        for (label k = off[c]; k < off[c + 1]; ++k) {
            const label f = cf[k];
            const scalar v = nbrOf(f, c, e);
            if (v == -kGreat) {
                front[f] = 1;
            } else {
                avg += v;
                ++cnt;
            }
        }
        return cnt > 0 ? avg / static_cast<scalar>(cnt) : e[c];
    };
    while (true) {
        std::vector<char> newFront(static_cast<std::size_t>(nFaces), 0);
        std::vector<scalar> nn(ext);
        label changed = 0;
        for (label f = 0; f < nFaces; ++f) {
            if (!isFront[f]) continue;
            if (ext[owner_[f]] == -kGreat) {
                nn[owner_[f]] = cellAverage(owner_[f], ext, newFront);
                ++changed;
            }
            if (f < nIn && ext[neighbour_[f]] == -kGreat) {
                nn[neighbour_[f]] = cellAverage(neighbour_[f], ext, newFront);
                ++changed;
            }
        }
        if (changed == 0) break;
        ext.swap(nn);
        isFront.swap(newFront);
    }
    for (label c = 0; c < n; ++c)
        if (norm[c] * norm[c] < kSmall * kSmall) norm[c] = ext[c];
}

void Overset::adjustPhi(scalar* phi, label nInternalFaces, std::ostream& log) const {
    // Coupled patches are refused on overset meshes, so only internal faces
    // can be fringe faces (OpenFOAM's swapBoundaryCellList gives a plain
    // boundary face its own cell's type).
    std::vector<scalar> ph(static_cast<std::size_t>(nInternalFaces));
    mem::copyBackendToHost(ph.data(), phi, sizeof(scalar) * static_cast<std::size_t>(nInternalFaces));
    label nZones = 0;
    for (label z : zoneID_) nZones = std::max(nZones, z + 1);
    std::vector<scalar> massIn(static_cast<std::size_t>(nZones), scalar(0));
    std::vector<scalar> massOut(static_cast<std::size_t>(nZones), scalar(0));
    const std::size_t nF = fringeFaces_.size();
    for (std::size_t i = 0; i < nF; ++i) {
        const scalar flux = fringeSign_[i] * ph[fringeFaces_[i]];
        if (flux < 0)
            massIn[fringeZone_[i]] -= flux;
        else
            massOut[fringeZone_[i]] += flux;
    }
    // VSMALL + sum(mag(phi)) over the internal faces.
    scalar total = 0;
    for (label f = 0; f < nInternalFaces; ++f) total += std::abs(ph[f]);
    total = scalar(1e-300) + total;
    std::vector<scalar> corr(static_cast<std::size_t>(nZones), scalar(1));
    for (label z = 0; z < nZones; ++z) {
        const scalar mo = std::abs(massOut[z]);
        if (mo > scalar(1e-300) && mo / total > scalar(1e-15)) {
            corr[z] = massIn[z] / massOut[z];
        } else if (std::abs(massIn[z]) / total > scalar(1e-8)) {
            log << "--> VelaCFD warning: oversetAdjustPhi: the continuity error cannot be removed by adjusting the "
                   "flow at the fringe faces of zone "
                << z << "\n";
        }
    }
    if (nF == 0) return;
    std::vector<scalar> scale(nF);
    for (std::size_t i = 0; i < nF; ++i) {
        const scalar flux = fringeSign_[i] * ph[fringeFaces_[i]];
        const scalar r = std::sqrt(corr[fringeZone_[i]]);
        scale[i] = flux < 0 ? scalar(1) / r : r;
    }
    Array<scalar> scaleD;
    scaleD.assign(scale);
    scaleFacesKernel(static_cast<label>(nF), fringeFacesD_.data(), scaleD.data(), phi);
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
