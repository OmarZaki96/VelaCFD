// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/overset.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/io/case.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"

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

// The halo of the extended addressing of a decomposed run: the base
// addressing's slots (processor faces), then the remote donors.
class OversetHalo final : public linalg::HaloExchange {
public:
    OversetHalo(std::shared_ptr<const linalg::HaloExchange> base, label baseHalo,
                std::shared_ptr<const parallel::RemoteCells> remote)
        : base_(std::move(base)), baseHalo_(baseHalo), remote_(std::move(remote)) {}
    void update(const scalar* x, scalar* halo) const override {
        if (base_) base_->update(x, halo);
        remote_->fetch(x, halo + baseHalo_);
    }
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors(
        const std::vector<long long>& ownGlobalIds) const override {
        std::vector<std::vector<std::pair<long long, scalar>>> out;
        if (base_) {
            out = base_->slotDonors(ownGlobalIds);
            if (parallel::any(static_cast<label>(out.size()) != baseHalo_)) return {};
        } else if (parallel::any(baseHalo_ != 0)) {
            return {};
        }
        std::vector<long long> ids(static_cast<std::size_t>(remote_->nSlots()));
        remote_->fetchHost(ownGlobalIds.data(), ids.data());
        for (long long id : ids) out.push_back({{id, scalar(1)}});
        return out;
    }

private:
    std::shared_ptr<const linalg::HaloExchange> base_;
    label baseHalo_;
    std::shared_ptr<const parallel::RemoteCells> remote_;
};

}  // namespace

Overset::~Overset() { linalg::blockNaturalDICDefault(false); }

Overset::Overset(const FvContext& ctx, std::vector<label> zoneID, overset::InverseDistanceSettings settings,
                 std::unique_ptr<Decomposition> decomposition)
    : ctx_(ctx), zoneID_(std::move(zoneID)), settings_(settings), dec_(std::move(decomposition)) {
    linalg::blockNaturalDICDefault(true);
    if (static_cast<label>(zoneID_.size()) != ctx.nCells()) {
        throw std::runtime_error("overset: zoneID has " + std::to_string(zoneID_.size()) + " values, the mesh " +
                                 std::to_string(ctx.nCells()) + " cells");
    }
    if (dec_) {
        // Only processor patches may be coupled.
        const label nGhostsProc = [&] {
            label k = 0;
            for (const Patch& p : ctx.mesh().patches())
                if (p.type == "processor") k += p.size;
            return k;
        }();
        if (ctx.nGhosts() != nGhostsProc)
            throw std::runtime_error("overset: coupled patches (cyclic, AMI) are not supported yet");
    } else if (ctx.nGhosts() > 0) {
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

bool Overset::wholeMeshSearch(const overset::InverseDistanceSettings& /*settings*/) {
    const char* v = std::getenv("VELA_OVERSET_WHOLE_MESH");
    return v && std::string(v) == "1";
}

void Overset::setStartCellTypes(const std::vector<label>& cellTypes) {
    if (!dec_ || !wholeMeshSearch(settings_)) {
        startTypes_ = cellTypes;
        return;
    }
    std::vector<int> counts;
    const std::vector<label> all = parallel::allGathervOf(cellTypes, &counts);
    const std::vector<label> addr = parallel::allGathervOf(dec_->cellAddr);
    startTypes_.assign(static_cast<std::size_t>(dec_->global.nCells), label(0));
    for (std::size_t i = 0; i < all.size() && i < addr.size(); ++i)
        startTypes_[static_cast<std::size_t>(addr[i])] = all[i];
}

bool Overset::suppressed(const std::string& name) const {
    std::string b = name;
    while (b.size() > 2 && b.compare(b.size() - 2, 2, "_0") == 0) b.resize(b.size() - 2);
    return suppressed_.count(b) != 0;
}

// Debug check of the per-processor search part against the whole mesh
// (VELA_OVERSET_PART_CHECK): own points, faces and cells bitwise.
void Overset::checkSearchPart(const PolyMesh& mesh, const MeshGeometry& gg) const {
    const Decomposition& d = *dec_;
    const PolyMesh& g = d.global;
    const overset::SearchPart s = overset::buildSearchPart(mesh, d.addr, zoneID_);
    long long badPoint = 0, badFace = 0, badCell = 0, badHalo = 0, badTopo = 0;
    for (std::size_t i = 0; i < mesh.points.size(); ++i) {
        const Vec3 a = mesh.points[i], b = g.points[static_cast<std::size_t>(d.pointAddr[i])];
        if (!(a.x == b.x && a.y == b.y && a.z == b.z)) ++badPoint;
    }
    const PolyMesh& sm = s.mesh;
    for (label f = 0; f < sm.nFaces(); ++f) {
        const label gf = s.faceGlobal[static_cast<std::size_t>(f)];
        const Vec3 a = s.geometry.faceCentres[f], b = gg.faceCentres[gf];
        const Vec3 aa = s.geometry.faceAreas[f], ba = gg.faceAreas[gf];
        if (!(a.x == b.x && a.y == b.y && a.z == b.z && aa.x == ba.x && aa.y == ba.y && aa.z == ba.z)) ++badFace;
        const label so = s.cellGlobal[static_cast<std::size_t>(sm.owner[f])];
        const label sn = f < sm.nInternalFaces() ? s.cellGlobal[static_cast<std::size_t>(sm.neighbour[f])] : -1;
        const label go = g.owner[gf], gn = gf < g.nInternalFaces() ? g.neighbour[gf] : -1;
        if (so != go || sn != gn) ++badTopo;
        if (sm.faceSize(f) != g.faceSize(gf)) {
            ++badTopo;
        } else {
            for (label k = 0; k < sm.faceSize(f); ++k)
                if (d.pointAddr[static_cast<std::size_t>(sm.face(f)[k])] != g.face(gf)[k]) {
                    ++badTopo;
                    break;
                }
        }
    }
    for (label c = 0; c < sm.nCells; ++c) {
        const Vec3 a = s.geometry.cellCentres[c], b = gg.cellCentres[s.cellGlobal[static_cast<std::size_t>(c)]];
        if (!(a.x == b.x && a.y == b.y && a.z == b.z)) ++(c < s.nOwn ? badCell : badHalo);
        if (c < s.nOwn && s.geometry.cellVolumes[c] != gg.cellVolumes[s.cellGlobal[static_cast<std::size_t>(c)]])
            ++badCell;
    }
    std::fprintf(stderr,
                 "overset part check rank %d: %lld points, %lld faces, %lld topology, %lld cells, %lld halo cells "
                 "differ (%ld own cells, %ld halo, %ld faces)\n",
                 parallel::myRank(), badPoint, badFace, badTopo, badCell, badHalo, long(s.nOwn),
                 long(sm.nCells - s.nOwn), long(sm.nFaces()));
}

// Debug check of the per-processor stencil against the whole-mesh one.
void Overset::checkDistributedStencil(const PolyMesh& mesh, const overset::CellCellStencil& G,
                                      const std::vector<label>& previous) const {
    const Decomposition& d = *dec_;
    const label n = ctx_.nCells();
    std::vector<label> prevOwn;
    if (static_cast<label>(previous.size()) == d.global.nCells)
        for (label c = 0; c < n; ++c) prevOwn.push_back(previous[static_cast<std::size_t>(d.cellAddr[c])]);
    const overset::DistributedStencil D =
        settings_.method == "cellVolumeWeight"
            ? overset::cellVolumeWeightDistributed(mesh, d.addr, zoneID_, prevOwn, settings_.layerRelax)
            : overset::inverseDistanceDistributed(mesh, d.addr, zoneID_, prevOwn, settings_);
    long long badType = 0, badWeight = 0, badStencil = 0, badGhost = 0, nInterp = 0;
    for (label c = 0; c < n; ++c) {
        const label gc = d.cellAddr[c];
        if (D.cellTypes[c] != G.cellTypes[gc]) ++badType;
        if (D.interpolationWeight[c] != G.interpolationWeight[gc]) ++badWeight;
        const label k0 = G.stencilOffsets[gc], k1 = G.stencilOffsets[gc + 1];
        const label j0 = D.stencilOffsets[c], j1 = D.stencilOffsets[c + 1];
        if (k1 > k0) ++nInterp;
        bool same = (k1 - k0) == (j1 - j0);
        for (label i = 0; same && i < k1 - k0; ++i) {
            const label dg = G.stencilCells[k0 + i];
            same = d.cellProc[static_cast<std::size_t>(dg)] == D.stencilProc[j0 + i] &&
                   d.cellLocal[static_cast<std::size_t>(dg)] == D.stencilLocal[j0 + i] &&
                   G.stencilWeights[k0 + i] == D.stencilWeights[j0 + i];
        }
        if (!same) ++badStencil;
    }
    for (std::size_t i = 0; i < D.ghostTypes.size() && i < ghostTypes_.size(); ++i)
        if (D.ghostTypes[i] != ghostTypes_[i]) ++badGhost;
    std::fprintf(stderr,
                 "overset stencil check rank %d: %lld types, %lld weights, %lld stencils, %lld ghost types differ "
                 "(%lld interpolated, %ld cells)\n",
                 parallel::myRank(), badType, badWeight, badStencil, badGhost, nInterp, long(n));
}

// Decomposed runs: each processor searches its own cells (the same stencil
// as the whole-mesh search, without a copy of the whole mesh).
void Overset::localStencil(const PolyMesh& mesh) {
    const Decomposition& d = *dec_;
    const label n = ctx_.nCells();
    const int me = parallel::myRank(), nr = parallel::nRanks();
    const bool fresh = !updated_ || (nUpdates_ == 1 && io::esiSince(2212));
    const std::vector<label> previous = fresh ? startTypes_ : stencil_.cellTypes;
    overset::DistributedStencil D =
        settings_.method == "cellVolumeWeight"
            ? overset::cellVolumeWeightDistributed(mesh, d.addr, zoneID_, previous, settings_.layerRelax)
            : overset::inverseDistanceDistributed(mesh, d.addr, zoneID_, previous, settings_);
    std::vector<label> recvCount(static_cast<std::size_t>(nr), 0);
    for (const auto& sl : D.remoteSlots) ++recvCount[static_cast<std::size_t>(sl.first)];
    remote_ = std::make_shared<parallel::RemoteCells>(std::move(D.sendCells), std::move(recvCount), n, 7451);
    overset::CellCellStencil& st = stencil_;
    st = overset::CellCellStencil{};
    st.cellTypes = std::move(D.cellTypes);
    st.interpolationWeight = std::move(D.interpolationWeight);
    st.interpolationCells = std::move(D.interpolationCells);
    st.stencilOffsets = std::move(D.stencilOffsets);
    st.stencilWeights = std::move(D.stencilWeights);
    st.stencilCells.reserve(D.stencilProc.size());
    for (std::size_t i = 0; i < D.stencilProc.size(); ++i) {
        const int p = D.stencilProc[i];
        const label c = D.stencilLocal[i];
        if (p == me) {
            st.stencilCells.push_back(c);
        } else {
            const auto it = std::lower_bound(D.remoteSlots.begin(), D.remoteSlots.end(), std::make_pair(p, c));
            st.stencilCells.push_back(n + static_cast<label>(it - D.remoteSlots.begin()));
        }
    }
    st.voxels = D.voxels;
    st.nZones = D.nZones;
    st.nCellsPerZone = std::move(D.nCellsPerZone);
    ghostTypes_ = std::move(D.ghostTypes);
}

void Overset::distributedStencil(const PolyMesh& mesh) {
    if (!wholeMeshSearch(settings_)) {
        localStencil(mesh);
        return;
    }
    Decomposition& d = *dec_;
    PolyMesh& g = d.global;
    const label n = ctx_.nCells();
    const int me = parallel::myRank();
    // The moved points of every processor in the undecomposed numbering.
    {
        std::vector<double> xyz(3 * mesh.points.size());
        for (std::size_t i = 0; i < mesh.points.size(); ++i) {
            xyz[3 * i] = double(mesh.points[i].x);
            xyz[3 * i + 1] = double(mesh.points[i].y);
            xyz[3 * i + 2] = double(mesh.points[i].z);
        }
        const std::vector<double> all = parallel::allGathervOf(xyz);
        const std::vector<label> ids = parallel::allGathervOf(d.pointAddr);
        for (std::size_t i = 0; i < ids.size(); ++i)
            g.points[static_cast<std::size_t>(ids[i])] =
                Vec3{scalar(all[3 * i]), scalar(all[3 * i + 1]), scalar(all[3 * i + 2])};
    }
    const MeshGeometry gg = computeGeometry(g);
    if (std::getenv("VELA_OVERSET_PART_CHECK")) checkSearchPart(mesh, gg);
    // v2412's first mesh-motion update sees every cell as calculated before
    // (as in update() for an undecomposed mesh).
    const bool fresh = !updated_ || (nUpdates_ == 1 && io::esiSince(2212));
    const std::vector<label> previous = fresh ? startTypes_ : globalTypes_;
    const overset::CellCellStencil G = settings_.method == "cellVolumeWeight"
                                           ? overset::cellVolumeWeight(g, gg, d.zoneID, previous, settings_.layerRelax)
                                           : overset::inverseDistance(g, gg, d.zoneID, previous, settings_);
    globalTypes_ = G.cellTypes;
    const std::size_t nG = G.cellTypes.size();
    std::vector<char> isInterp(nG, 0);
    for (label c : G.interpolationCells) isInterp[static_cast<std::size_t>(c)] = 1;

    // Remote donors of this processor's interpolated cells: slots ordered
    // by processor, then global cell.
    std::vector<std::pair<int, label>> slots;
    for (label c = 0; c < n; ++c) {
        const label gc = d.cellAddr[static_cast<std::size_t>(c)];
        if (!isInterp[static_cast<std::size_t>(gc)]) continue;
        for (label k = G.stencilOffsets[gc]; k < G.stencilOffsets[gc + 1]; ++k) {
            const label dg = G.stencilCells[k];
            const int p = d.cellProc[static_cast<std::size_t>(dg)];
            if (p != me) slots.push_back({p, dg});
        }
    }
    std::sort(slots.begin(), slots.end());
    slots.erase(std::unique(slots.begin(), slots.end()), slots.end());
    const int nr = parallel::nRanks();
    std::vector<label> recvCount(static_cast<std::size_t>(nr), 0);
    for (const auto& sl : slots) ++recvCount[static_cast<std::size_t>(sl.first)];
    auto slotOf = [&](int p, label dg) {
        return static_cast<label>(std::lower_bound(slots.begin(), slots.end(), std::make_pair(p, dg)) - slots.begin());
    };
    // What the other processors need from this one (the same rule on their
    // side): per processor, its interpolated cells' donors owned here.
    std::vector<std::vector<label>> needed(static_cast<std::size_t>(nr));
    for (std::size_t gc = 0; gc < nG; ++gc) {
        if (!isInterp[gc]) continue;
        const int p = d.cellProc[gc];
        if (p == me) continue;
        for (label k = G.stencilOffsets[gc]; k < G.stencilOffsets[gc + 1]; ++k) {
            const label dg = G.stencilCells[k];
            if (d.cellProc[static_cast<std::size_t>(dg)] == me) needed[static_cast<std::size_t>(p)].push_back(dg);
        }
    }
    std::vector<std::vector<label>> sendCells(static_cast<std::size_t>(nr));
    for (std::size_t p = 0; p < needed.size(); ++p) {
        std::vector<label>& v = needed[p];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        for (label dg : v) sendCells[p].push_back(d.cellLocal[static_cast<std::size_t>(dg)]);
    }
    remote_ = std::make_shared<parallel::RemoteCells>(std::move(sendCells), std::move(recvCount), n, 7451);

    // The stencil of this processor's cells.
    overset::CellCellStencil& st = stencil_;
    st = overset::CellCellStencil{};
    st.cellTypes.resize(static_cast<std::size_t>(n));
    st.interpolationWeight.resize(static_cast<std::size_t>(n));
    st.stencilOffsets.assign(static_cast<std::size_t>(n) + 1, 0);
    for (label c = 0; c < n; ++c) {
        const label gc = d.cellAddr[static_cast<std::size_t>(c)];
        st.cellTypes[c] = G.cellTypes[gc];
        st.interpolationWeight[c] = G.interpolationWeight[gc];
        if (isInterp[static_cast<std::size_t>(gc)]) {
            st.interpolationCells.push_back(c);
            for (label k = G.stencilOffsets[gc]; k < G.stencilOffsets[gc + 1]; ++k) {
                const label dg = G.stencilCells[k];
                const int p = d.cellProc[static_cast<std::size_t>(dg)];
                st.stencilCells.push_back(p == me ? d.cellLocal[static_cast<std::size_t>(dg)] : n + slotOf(p, dg));
                st.stencilWeights.push_back(G.stencilWeights[k]);
            }
        }
        st.stencilOffsets[c + 1] = static_cast<label>(st.stencilCells.size());
    }
    st.voxels = G.voxels;
    st.nZones = G.nZones;
    st.nCellsPerZone = G.nCellsPerZone;

    // The cell type across each processor face.
    const FvMesh& fm = ctx_.mesh();
    const label nPolyIn = fm.nPolyInternalFaces();
    ghostTypes_.assign(static_cast<std::size_t>(fm.nGhosts()), overset::calculated);
    for (label i = 0; i < fm.nGhosts(); ++i) {
        const label pf = fm.polyFaces()[static_cast<std::size_t>(nPolyIn + i)];
        const label gf = d.faceAddr[static_cast<std::size_t>(pf)];
        const label gc = d.cellAddr[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(pf)])];
        if (gf >= static_cast<label>(g.neighbour.size()))
            throw std::logic_error("overset: a processor face is not an internal face of the undecomposed mesh");
        const label other = g.owner[gf] == gc ? g.neighbour[gf] : g.owner[gf];
        ghostTypes_[static_cast<std::size_t>(i)] = G.cellTypes[other];
    }
    if (std::getenv("VELA_OVERSET_PART_CHECK")) checkDistributedStencil(mesh, G, previous);
}

void Overset::update(const PolyMesh& mesh, const MeshGeometry& geometry) {
    if (dec_) {
        distributedStencil(mesh);
    } else {
        // v2412 builds no stencil at start-up (its cellCellStencil is made
        // with doUpdate false), so the first mesh-motion update sees every
        // cell as calculated before (no hole->calculated conversions).
        const bool fresh = !updated_ || (nUpdates_ == 1 && io::esiSince(2212));
        const std::vector<label> previous = fresh ? startTypes_ : stencil_.cellTypes;
        stencil_ = settings_.method == "cellVolumeWeight"
                       ? overset::cellVolumeWeight(mesh, geometry, zoneID_, previous, settings_.layerRelax)
                       : overset::inverseDistance(mesh, geometry, zoneID_, previous, settings_);
    }
    updated_ = true;
    ++nUpdates_;
    const label n = ctx_.nCells();
    std::vector<scalar> factor(static_cast<std::size_t>(n), scalar(0));
    for (label c : stencil_.interpolationCells) factor[c] = stencil_.interpolationWeight[c];
    cellTypesD_.assign(stencil_.cellTypes);
    {
        std::vector<label> ext(stencil_.cellTypes);
        if (dec_) ext.insert(ext.end(), ghostTypes_.begin(), ghostTypes_.end());
        cellTypesExtD_.assign(ext);
    }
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
    if (!base.interfaces().empty() && !dec_) {
        throw std::runtime_error("overset: coupled patches (cyclic, AMI, processor) are not supported yet");
    }
    nBaseCoeffs_ = base.nCoeffs();
    nBaseFaces_ = base.nFaces();
    nBaseIfCoeffs_ = base.interfaces().nCoeffs;
    {
        const linalg::InterfaceAddressing& bi = base.interfaces();
        std::vector<label> rows(static_cast<std::size_t>(bi.nCoeffs), -1);
        for (std::size_t e = 0; e < bi.coeff.size(); ++e) rows[static_cast<std::size_t>(bi.coeff[e])] = bi.row[e];
        ifCoeffRowD_.assign(rows);
    }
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
    std::vector<label> remoteEntries;  // stencil entries with a remote donor
    for (label c = 0; c < n; ++c) {
        for (label k = stencil_.stencilOffsets[c]; k < stencil_.stencilOffsets[c + 1]; ++k) {
            const label d = stencil_.stencilCells[k];
            if (d >= n) {
                remoteEntries.push_back(k);
                continue;
            }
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
    std::vector<char> isRemote(static_cast<std::size_t>(nEntries), 0);
    for (label k : remoteEntries) isRemote[static_cast<std::size_t>(k)] = 1;
    for (label k = 0; k < nEntries; ++k)
        if (!isRemote[static_cast<std::size_t>(k)]) entryFace[k] = oldToNew[entryFace[k]];
    faceMapD_.assign(std::vector<label>(oldToNew.begin(), oldToNew.begin() + nf0));
    if (base.interfaces().empty() && remoteEntries.empty()) {
        extended_ = std::make_unique<linalg::LduAddressing>(n, newLower, newUpper);
    } else {
        // The base interfaces (processor faces), then one coefficient per
        // remote donor entry: a one-sided coupling of the acceptor's row to
        // the donor's halo slot (after the base slots).
        linalg::InterfaceAddressing ia = base.interfaces();
        const label baseHalo = base.nHalo();
        for (label k : remoteEntries) {
            label c = 0;
            while (stencil_.stencilOffsets[c + 1] <= k) ++c;
            const label coeff = ia.nCoeffs++;
            ia.coeff.push_back(coeff);
            ia.row.push_back(c);
            ia.col.push_back(n + baseHalo + (stencil_.stencilCells[k] - n));
            if (!ia.weight.empty()) ia.weight.push_back(scalar(1));
            if (!ia.diagShare.empty()) ia.diagShare.push_back(scalar(1));
            entryFace[k] = nf + coeff;
            entryUpper[k] = 1;
        }
        extended_ = std::make_unique<linalg::LduAddressing>(n, newLower, newUpper, std::move(ia));
        if (dec_) extended_->setHaloExchange(std::make_shared<OversetHalo>(base.haloExchange(), baseHalo, remote_));
    }
    entryFacesD_.assign(entryFace);
    entryUpperD_.assign(entryUpper);

    fringeFaces_.clear();
    fringeZone_.clear();
    fringeSign_.clear();
    fringeCount_.clear();
    const std::vector<label>& ct = stencil_.cellTypes;
    for (label f = 0; f < static_cast<label>(mesh.neighbour.size()); ++f) {
        const label to = ct[mesh.owner[f]], tn = ct[mesh.neighbour[f]];
        const bool ownCalc = to == overset::calculated && tn == overset::interpolated;
        const bool neiCalc = to == overset::interpolated && tn == overset::calculated;
        if (!ownCalc && !neiCalc) continue;
        fringeFaces_.push_back(f);
        fringeSign_.push_back(ownCalc ? 1 : -1);
        fringeZone_.push_back(zoneID_[mesh.owner[f]]);
        fringeCount_.push_back(1);
    }
    if (dec_) {
        // Processor faces (FvMesh coupled faces, oriented out of this
        // processor's cell): both sides scale them, only the calculated
        // side counts them.
        const FvMesh& fm = ctx_.mesh();
        const label nPolyIn = fm.nPolyInternalFaces();
        for (label i = 0; i < fm.nGhosts(); ++i) {
            const label pf = fm.polyFaces()[static_cast<std::size_t>(nPolyIn + i)];
            const label c = mesh.owner[static_cast<std::size_t>(pf)];
            const label to = ct[c], tn = ghostTypes_[static_cast<std::size_t>(i)];
            const bool ownCalc = to == overset::calculated && tn == overset::interpolated;
            const bool neiCalc = to == overset::interpolated && tn == overset::calculated;
            if (!ownCalc && !neiCalc) continue;
            fringeFaces_.push_back(nPolyIn + i);
            fringeSign_.push_back(ownCalc ? 1 : -1);
            fringeZone_.push_back(zoneID_[c]);
            fringeCount_.push_back(ownCalc ? 1 : 0);
        }
    }
    nZones_ = 0;
    if (dec_) {
        nZones_ = stencil_.nZones;
    } else {
        for (label z : zoneID_) nZones_ = std::max(nZones_, z + 1);
    }
    fringeFacesD_.assign(fringeFaces_);
    fringeZoneD_.assign(fringeZone_);
    fringeCountD_.assign(std::vector<label>(fringeCount_.begin(), fringeCount_.end()));
    fringeSignD_.assign(std::vector<scalar>(fringeSign_.begin(), fringeSign_.end()));
    owner_ = mesh.owner;
    neighbour_ = mesh.neighbour;
    {
        std::vector<label> src(ct.size(), -1);
        for (std::size_t f = 0; f < neighbour_.size(); ++f) {
            const label o = owner_[f], nb = neighbour_[f];
            if (ct[o] == overset::hole && ct[nb] == overset::calculated) {
                src[static_cast<std::size_t>(o)] = nb;
            } else if (ct[o] == overset::calculated && ct[nb] == overset::hole) {
                src[static_cast<std::size_t>(nb)] = o;
            }
        }
        std::vector<label> cells, from;
        for (std::size_t c = 0; c < src.size(); ++c) {
            if (src[c] < 0) continue;
            cells.push_back(static_cast<label>(c));
            from.push_back(src[c]);
        }
        holeCellsD_.assign(cells);
        holeSrcD_.assign(from);
    }
}

template <class T>
bool Overset::copyHoleNeighbours(T* psi) const {
    const label n = static_cast<label>(holeCellsD_.size());
    if (n == 0) return false;
    const label* cells = holeCellsD_.data();
    const label* from = holeSrcD_.data();
    parallel_for(n, VELA_LAMBDA(label i) { psi[cells[i]] = psi[from[i]]; });
    return true;
}

template bool Overset::copyHoleNeighbours<scalar>(scalar*) const;
template bool Overset::copyHoleNeighbours<Vec3>(Vec3*) const;

void Overset::printAnalysis(std::ostream& os) const {
    const overset::CellCellStencil& st = stencil_;
    const label n = ctx_.nCells();
    label c[7] = {n, st.count(overset::calculated), st.count(overset::interpolated), st.count(overset::hole), 0, 0, 0};
    for (label cell : st.interpolationCells) {
        bool local = false, remote = false;
        for (label k = st.stencilOffsets[cell]; k < st.stencilOffsets[cell + 1]; ++k)
            (st.stencilCells[k] >= n ? remote : local) = true;
        if (remote)
            ++c[local ? 5 : 6];
        else if (local)
            ++c[4];
    }
    if (dec_)
        for (label& x : c) x = static_cast<label>(parallel::sum(static_cast<long long>(x)));
    os << "Overset analysis : nCells : " << c[0] << "\n"
       << "    calculated   : " << c[1] << "\n"
       << "    interpolated : " << c[2];
    if (settings_.method != "cellVolumeWeight")
        os << " (interpolated from local:" << c[4] << "  mixed local/remote:" << c[5] << "  remote:" << c[6] << ")";
    os << "\n"
       << "    hole         : " << c[3] << "\n\n";
}

void Overset::stabiliseNorm(std::vector<scalar>& norm) const {
    // OpenFOAM v2412 oversetFvMeshBase::normalisation: rows with |norm| <
    // SMALL (hole cells) take a value extrapolated from the live cells, a
    // front walking into the holes one cell layer per pass (each cell the
    // mean of its valid neighbours, Jacobi). In decomposed runs the walk
    // crosses processor faces (swapBoundaryCellList, syncFaceList).
    constexpr scalar kSmall = scalar(1e-15), kGreat = scalar(1e15);
    const label n = static_cast<label>(norm.size());
    bool any = false;
    for (scalar x : norm) any = any || x * x < kSmall * kSmall;
    if (dec_ ? !parallel::any(any) : !any) return;
    const std::vector<label>& types = stencil_.cellTypes;
    const label nFaces = static_cast<label>(owner_.size());
    const label nIn = static_cast<label>(neighbour_.size());
    // Processor faces: poly face -> ghost slot (FvMesh processor faces
    // follow the internal faces).
    std::vector<label> slotOf;
    label nGhosts = 0;
    if (dec_) {
        const FvMesh& fm = ctx_.mesh();
        const label nPolyIn = fm.nPolyInternalFaces();
        nGhosts = fm.nGhosts();
        slotOf.assign(static_cast<std::size_t>(nFaces), -1);
        for (label i = 0; i < nGhosts; ++i)
            slotOf[static_cast<std::size_t>(fm.polyFaces()[static_cast<std::size_t>(nPolyIn + i)])] = i;
    }
    // The neighbouring cells' values across the processor faces.
    auto swap = [&](const std::vector<scalar>& cells) {
        std::vector<scalar> h(cells);
        h.resize(static_cast<std::size_t>(n + nGhosts), scalar(0));
        Array<scalar> a(n + nGhosts);
        a.assign(h);
        ctx_.fillGhosts(a.data());
        h = a.toHost();
        return std::vector<scalar>(h.begin() + n, h.end());
    };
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
    if (dec_)
        for (label f = nIn; f < nFaces; ++f) {
            const label k = slotOf[static_cast<std::size_t>(f)];
            if (k < 0) continue;
            if ((types[owner_[f]] == overset::hole) != (ghostTypes_[static_cast<std::size_t>(k)] == overset::hole))
                isFront[f] = 1;
        }
    std::vector<scalar> nbrExt;
    // A plain boundary face's neighbour value is its own cell's.
    auto nbrOf = [&](label f, label c, const std::vector<scalar>& e) {
        if (f < nIn) return e[owner_[f] == c ? neighbour_[f] : owner_[f]];
        if (dec_) {
            const label k = slotOf[static_cast<std::size_t>(f)];
            if (k >= 0) return nbrExt[static_cast<std::size_t>(k)];
        }
        return e[owner_[f]];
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
        if (dec_) nbrExt = swap(ext);
        std::vector<char> newFront(static_cast<std::size_t>(nFaces), 0);
        std::vector<scalar> nn(ext);
        std::vector<scalar> averaged(dec_ ? static_cast<std::size_t>(n) : 0, scalar(0));
        label changed = 0;
        for (label f = 0; f < nFaces; ++f) {
            if (!isFront[f]) continue;
            if (ext[owner_[f]] == -kGreat) {
                nn[owner_[f]] = cellAverage(owner_[f], ext, newFront);
                if (dec_) averaged[owner_[f]] = 1;
                ++changed;
            }
            if (f < nIn && ext[neighbour_[f]] == -kGreat) {
                nn[neighbour_[f]] = cellAverage(neighbour_[f], ext, newFront);
                if (dec_) averaged[neighbour_[f]] = 1;
                ++changed;
            }
        }
        if (dec_ ? !parallel::any(changed > 0) : changed == 0) break;
        if (dec_) {
            // syncFaceList(maxEqOp): a processor face the other side put
            // on the front (it averaged its cell there and saw this side's
            // cell invalid) is on this side's front too.
            const std::vector<scalar> nbrAveraged = swap(averaged);
            for (label f = nIn; f < nFaces; ++f) {
                const label k = slotOf[static_cast<std::size_t>(f)];
                if (k >= 0 && nbrAveraged[static_cast<std::size_t>(k)] != 0 && ext[owner_[f]] == -kGreat)
                    newFront[f] = 1;
            }
        }
        ext.swap(nn);
        isFront.swap(newFront);
    }
    for (label c = 0; c < n; ++c)
        if (norm[c] * norm[c] < kSmall * kSmall) norm[c] = ext[c];
}

void Overset::adjustPhi(scalar* phi, label nInternalFaces, std::ostream& log) const {
    // Fringe faces: internal faces, and in decomposed runs the processor
    // faces (OpenFOAM's swapBoundaryCellList gives a plain boundary face
    // its own cell's type, so those never are).
    std::vector<scalar> ph(static_cast<std::size_t>(nInternalFaces));
    mem::copyBackendToHost(ph.data(), phi, sizeof(scalar) * static_cast<std::size_t>(nInternalFaces));
    const label nZones = nZones_;
    std::vector<scalar> massIn(static_cast<std::size_t>(nZones), scalar(0));
    std::vector<scalar> massOut(static_cast<std::size_t>(nZones), scalar(0));
    const std::size_t nF = fringeFaces_.size();
    for (std::size_t i = 0; i < nF; ++i) {
        if (!fringeCount_[i]) continue;
        const scalar flux = fringeSign_[i] * ph[fringeFaces_[i]];
        if (flux < 0)
            massIn[fringeZone_[i]] -= flux;
        else
            massOut[fringeZone_[i]] += flux;
    }
    // VSMALL + sum(mag(phi)) over the internal faces (of every processor;
    // the processor faces are not internal).
    const label nSum = dec_ ? ctx_.mesh().nPolyInternalFaces() : nInternalFaces;
    scalar total = 0;
    for (label f = 0; f < nSum; ++f) total += std::abs(ph[f]);
    if (dec_) {
        total = parallel::sum(total);
        for (label z = 0; z < nZones; ++z) {
            massIn[z] = parallel::sum(massIn[z]);
            massOut[z] = parallel::sum(massOut[z]);
        }
    }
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

void Overset::adjustPhiV2412(scalar* phi, label nInternalFaces, label zoneId) const {
    (void)nInternalFaces;
    const label nF = static_cast<label>(fringeFaces_.size());
    if (nF == 0 && !dec_) return;
    // Internal fringe faces: flux out of the calculated cell; processor
    // faces (after the polyMesh internal faces, oriented out of this
    // processor's cell) count on their calculated side, in their zone only.
    const label nPI = ctx_.mesh().nPolyInternalFaces();
    const label* faces = fringeFacesD_.data();
    const label* zone = fringeZoneD_.data();
    const label* count = fringeCountD_.data();
    const scalar* sign = fringeSignD_.data();
    const SumsMaxes<2> m = parallel_sum<SumsMaxes<2>>(
        nF, VELA_LAMBDA(label i) {
            SumsMaxes<2> t;
            const label f = faces[i];
            const bool internal = f < nPI;
            if (internal ? (zoneId != -1 && zone[i] != zoneId) : (zone[i] != zoneId || !count[i])) return t;
            const scalar flux = internal ? -sign[i] * phi[f] : phi[f];
            if (flux < 0)
                t.v[0] -= flux;
            else
                t.v[1] += flux;
            return t;
        });
    scalar massIn = m.v[0], massOut = m.v[1];
    if (dec_) {
        massIn = parallel::sum(massIn);
        massOut = parallel::sum(massOut);
    }
    const scalar massCorr = massIn / (massOut + scalar(1e-15));
    if (nF == 0) return;
    const scalar r = std::sqrt(massCorr);
    parallel_for(
        nF, VELA_LAMBDA(label i) {
            const label f = faces[i];
            if (f < nPI) {
                if (zoneId != -1 && zone[i] != zoneId) return;
                const scalar flux = -sign[i] * phi[f];
                phi[f] = flux < 0 ? phi[f] / r : phi[f] * r;
            } else {
                if (zone[i] != zoneId) return;
                const scalar flux = sign[i] > 0 ? phi[f] : -phi[f];
                if (flux >= 0) phi[f] *= massCorr;
            }
        });
}

template <class T>
void Overset::interpolate(T* psi) const {
    const label nI = static_cast<label>(stencil_.interpolationCells.size());
    const label n = ctx_.nCells();
    if (remote_) {
        // Decomposed: the remote donors' values after the own cells
        // (collective, also where this processor interpolates nothing).
        Array<T> work(n + remote_->nSlots());
        copyKernel(n, static_cast<const T*>(psi), work.data());
        remote_->fetch(static_cast<const T*>(psi), work.data() + n);
        if (nI == 0) return;
        interpolateKernel(nI, interpCellsD_.data(), offsetsD_.data(), donorsD_.data(), weightsD_.data(),
                          factorD_.data(), static_cast<const T*>(work.data()), psi);
        return;
    }
    if (nI == 0) return;
    Array<T> work(n);
    copyKernel(n, static_cast<const T*>(psi), work.data());
    interpolateKernel(nI, interpCellsD_.data(), offsetsD_.data(), donorsD_.data(), weightsD_.data(), factorD_.data(),
                      static_cast<const T*>(work.data()), psi);
}

template void Overset::interpolate<scalar>(scalar*) const;
template void Overset::interpolate<Vec3>(Vec3*) const;
template void Overset::interpolate<Tensor>(Tensor*) const;

}  // namespace vela::fv
