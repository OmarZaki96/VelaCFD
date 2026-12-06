// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/parallel/ami_halo.hpp"

#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/core/tensor.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::parallel {

namespace {

constexpr int kAmiTag = 30001;

template <class T>
void gatherKernel(label n, const label* cells, const T* x, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = x[cells[i]]; });
}

template <class T>
void combineKernel(label nSlots, const label* slots, const label* offsets, const label* donors, const scalar* w,
                   const label* localCells, label nLocal, const T* x, const T* recv, T* ghosts) {
    parallel_for(
        nSlots, VELA_LAMBDA(label s) {
            const label k0 = offsets[s], k1 = offsets[s + 1];
            T v = w[k0] * (donors[k0] < nLocal ? x[localCells[donors[k0]]] : recv[donors[k0] - nLocal]);
            for (label k = k0 + 1; k < k1; ++k) {
                const label d = donors[k];
                v = v + w[k] * (d < nLocal ? x[localCells[d]] : recv[d - nLocal]);
            }
            ghosts[slots[s]] = v;
        });
}

// Sends sendValues[sendOffsets...] to sendProcs and receives
// recvOffsets-sized blocks from recvProcs (host buffers).
template <class T>
std::vector<T> amiExchange(const AmiHaloPlan& p, const std::vector<T>& send) {
    std::vector<T> recv(static_cast<std::size_t>(p.recvOffsets.back()));
    Exchange ex;
    for (std::size_t i = 0; i < p.recvProcs.size(); ++i) {
        const label a = p.recvOffsets[i], b = p.recvOffsets[i + 1];
        ex.receive(p.recvProcs[i], kAmiTag, recv.data() + a, sizeof(T) * static_cast<std::size_t>(b - a));
    }
    for (std::size_t i = 0; i < p.sendProcs.size(); ++i) {
        const label a = p.sendOffsets[i], b = p.sendOffsets[i + 1];
        ex.send(p.sendProcs[i], kAmiTag, send.data() + a, sizeof(T) * static_cast<std::size_t>(b - a));
    }
    ex.waitAll();
    return recv;
}

}  // namespace

AmiHalo::AmiHalo(AmiHaloPlan plan, label nCells) : plan_(std::move(plan)), nCells_(nCells) {
    const AmiHaloPlan& p = plan_;
    if (p.slotOffsets.size() != p.slots.size() + 1 || p.donors.size() != p.weights.size() ||
        static_cast<std::size_t>(p.slotOffsets.back()) != p.donors.size() ||
        p.sendOffsets.size() != p.sendProcs.size() + 1 || p.recvOffsets.size() != p.recvProcs.size() + 1) {
        throw std::logic_error("AmiHalo: inconsistent plan");
    }
    slots_.assign(p.slots);
    slotOffsets_.assign(p.slotOffsets);
    donors_.assign(p.donors);
    weights_.assign(p.weights);
    localCells_.assign(p.localCells);
    sendCells_.assign(p.sendCells);
    sendDev_.resize(static_cast<label>(sizeof(SymmTensorGrad) * p.sendCells.size()));
    recvDev_.resize(static_cast<label>(sizeof(SymmTensorGrad) * static_cast<std::size_t>(p.recvOffsets.back())));
}

template <class T>
void AmiHalo::updateInto(const T* x, T* ghosts) const {
    static_assert(sizeof(T) <= sizeof(SymmTensorGrad), "AmiHalo: cell type larger than a symmTensor gradient");
    const AmiHaloPlan& p = plan_;
    const label ns = static_cast<label>(p.sendCells.size());
    const label nr = p.recvOffsets.back();
    // Device buffers are sized at construction (for the largest cell type),
    // so nothing is allocated here.
    T* sendDev = reinterpret_cast<T*>(sendDev_.data());
    T* recvDev = reinterpret_cast<T*>(recvDev_.data());
    const label nSlots = static_cast<label>(p.slots.size());
    if (deviceComm()) {
        // GPU to GPU through NCCL, queued on the current stream (no host
        // wait; recordable in a CUDA graph). One message per neighbour and
        // direction, so the order of the lists needs no agreement.
        if (ns > 0) gatherKernel(ns, sendCells_.data(), x, sendDev);
        std::vector<DeviceTransfer> t;
        for (std::size_t i = 0; i < p.recvProcs.size(); ++i) {
            const label a = p.recvOffsets[i], b = p.recvOffsets[i + 1];
            t.push_back({p.recvProcs[i], false, recvDev + a, sizeof(T) * static_cast<std::size_t>(b - a)});
        }
        for (std::size_t i = 0; i < p.sendProcs.size(); ++i) {
            const label a = p.sendOffsets[i], b = p.sendOffsets[i + 1];
            t.push_back({p.sendProcs[i], true, sendDev + a, sizeof(T) * static_cast<std::size_t>(b - a)});
        }
        ++execCounters().haloExchanges;
        deviceExchange(t);
        if (nSlots == 0) return;
        combineKernel(nSlots, slots_.data(), slotOffsets_.data(), donors_.data(), weights_.data(), localCells_.data(),
                      static_cast<label>(p.localCells.size()), x, recvDev, ghosts);
        return;
    }
    std::vector<T> send(static_cast<std::size_t>(ns));
    if (ns > 0) {
        gatherKernel(ns, sendCells_.data(), x, sendDev);
        mem::copyBackendToHost(send.data(), sendDev, sizeof(T) * static_cast<std::size_t>(ns));
    }
    const std::vector<T> recv = amiExchange(p, send);
    if (nSlots == 0) return;
    if (nr > 0) mem::copyHostToBackend(recvDev, recv.data(), sizeof(T) * static_cast<std::size_t>(nr));
    combineKernel(nSlots, slots_.data(), slotOffsets_.data(), donors_.data(), weights_.data(), localCells_.data(),
                  static_cast<label>(p.localCells.size()), x, recvDev, ghosts);
}

std::shared_ptr<const AmiHalo> AmiHalo::coarsened(const std::vector<label>& agg, label nCoarse) const {
    AmiHaloPlan c = plan_;
    for (label& cell : c.localCells) cell = agg.at(static_cast<std::size_t>(cell));
    for (label& cell : c.sendCells) cell = agg.at(static_cast<std::size_t>(cell));
    return std::make_shared<const AmiHalo>(std::move(c), nCoarse);
}

std::vector<std::vector<std::pair<long long, scalar>>> AmiHalo::slotDonors(
    const std::vector<long long>& ownGlobalIds) const {
    const AmiHaloPlan& p = plan_;
    std::vector<long long> send;
    for (label c : p.sendCells) send.push_back(ownGlobalIds.at(static_cast<std::size_t>(c)));
    const std::vector<long long> recv = amiExchange(p, send);
    const label nLocal = static_cast<label>(p.localCells.size());
    label nSlots = 0;
    for (label s : p.slots) nSlots = std::max(nSlots, s + 1);
    std::vector<std::vector<std::pair<long long, scalar>>> out(static_cast<std::size_t>(nSlots));
    for (std::size_t s = 0; s < p.slots.size(); ++s) {
        auto& o = out[static_cast<std::size_t>(p.slots[s])];
        for (label k = p.slotOffsets[s]; k < p.slotOffsets[s + 1]; ++k) {
            const label d = p.donors[k];
            const long long gid = d < nLocal ? ownGlobalIds.at(static_cast<std::size_t>(p.localCells[d]))
                                             : recv[static_cast<std::size_t>(d - nLocal)];
            o.emplace_back(gid, p.weights[k]);
        }
    }
    return out;
}

template void AmiHalo::updateInto<scalar>(const scalar*, scalar*) const;
template void AmiHalo::updateInto<Vec3>(const Vec3*, Vec3*) const;
template void AmiHalo::updateInto<Tensor>(const Tensor*, Tensor*) const;
template void AmiHalo::updateInto<SymmTensor>(const SymmTensor*, SymmTensor*) const;
template void AmiHalo::updateInto<SymmTensorGrad>(const SymmTensorGrad*, SymmTensorGrad*) const;

namespace {

class AmiLduHalo final : public linalg::HaloExchange {
public:
    explicit AmiLduHalo(std::shared_ptr<const AmiHalo> h) : halo_(std::move(h)) {}
    void update(const scalar* x, scalar* halo) const override { halo_->updateInto(x, halo); }
    std::shared_ptr<const linalg::HaloExchange> coarsened(const std::vector<label>& agg, label nCoarse) const override {
        return std::make_shared<const AmiLduHalo>(halo_->coarsened(agg, nCoarse));
    }
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors(
        const std::vector<long long>& ownGlobalIds) const override {
        return halo_->slotDonors(ownGlobalIds);
    }

private:
    std::shared_ptr<const AmiHalo> halo_;
};

class CombinedHalo final : public linalg::HaloExchange {
public:
    explicit CombinedHalo(std::vector<std::shared_ptr<const linalg::HaloExchange>> p) : parts_(std::move(p)) {}
    void update(const scalar* x, scalar* halo) const override {
        for (const auto& h : parts_) h->update(x, halo);
    }
    std::shared_ptr<const linalg::HaloExchange> coarsened(const std::vector<label>& agg, label nCoarse) const override {
        std::vector<std::shared_ptr<const linalg::HaloExchange>> c;
        for (const auto& h : parts_) {
            auto ch = h->coarsened(agg, nCoarse);
            if (!ch) return nullptr;
            c.push_back(std::move(ch));
        }
        return std::make_shared<const CombinedHalo>(std::move(c));
    }
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors(
        const std::vector<long long>& ownGlobalIds) const override {
        std::vector<std::vector<std::pair<long long, scalar>>> out;
        for (const auto& h : parts_) {
            auto d = h->slotDonors(ownGlobalIds);
            if (d.size() > out.size()) out.resize(d.size());
            for (std::size_t s = 0; s < d.size(); ++s)
                if (!d[s].empty()) out[s] = std::move(d[s]);
        }
        return out;
    }

private:
    std::vector<std::shared_ptr<const linalg::HaloExchange>> parts_;
};

}  // namespace

std::shared_ptr<const linalg::HaloExchange> combineHalos(
    std::vector<std::shared_ptr<const linalg::HaloExchange>> parts) {
    if (parts.size() == 1) return parts[0];
    return std::make_shared<const CombinedHalo>(std::move(parts));
}

std::shared_ptr<const linalg::HaloExchange> makeLduHalo(std::shared_ptr<const AmiHalo> halo) {
    return std::make_shared<const AmiLduHalo>(std::move(halo));
}

}  // namespace vela::parallel
